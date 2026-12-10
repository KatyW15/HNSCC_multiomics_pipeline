#!/usr/bin/env python3
"""Pass/warn/fail QC verdict for a batch of tumor/normal WGS samples.

Collects per-sample metrics from tool outputs, grades them against a thresholds file and writes
tables for MultiQC (custom content) plus one plain TSV for scripts and pipeline gating.

Inputs (each optional; anything missing is reported as 'na', never an error):
  --samplesheet  CSV with columns patient,sex,status,sample (sarek csv/recalibrated.csv; status 1 = tumor)
  --picard       folder with <sample>.gc_bias.summary_metrics, .wgs_metrics, .alignment_summary_metrics,
                 .insert_size_metrics (any depth below it)
  --markdup      folder with <sample>.*metrics from MarkDuplicates (sarek reports/markduplicates)
  --somalier     folder with somalier relate output (*.samples.tsv, *.pairs.tsv)
  --gatk-contam  folder with <sample>.contamination.table from GATK CalculateContamination, one per sample
                 (made by post_sarek_qc.sbatch from sarek's Mutect2 pileup tables; tumors matched to their normal)
  --contamination folder searched for ASCAT *.purityploidy.txt (sarek variant_calling, named <tumor>_vs_<normal>)
  --thresholds   JSON (qc_thresholds.json)

Sample names: the samplesheet status decides tumor/normal, and a name that contains "_tumor" or "_normal"
must agree with it. Any disagreement stops the script (exit 2) before anything is written; samples are never
renamed or relabelled.

Outputs in --outdir:
  qc_summary.tsv          one row per sample: values, per-check grades, overall, reasons
  qc_verdict_mqc.tsv      MultiQC table: overall + per-check grades + reasons
  qc_metrics_mqc.tsv      MultiQC table: the graded values
  qc_thresholds_mqc.html  MultiQC section listing the thresholds in force
Standard library only (Python >= 3.6).
"""
import argparse
import csv
import glob
import html
import json
import math
import os
import re
import sys

GRADES = ["na", "pass", "warn", "fail"]  # increasing severity


# ---------------------------------------------------------------- parsing helpers
def num(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(v) else v


def picard_rows(path):
    """Rows of the first metrics table in a Picard/GATK metrics file, as dicts."""
    rows, header, in_table = [], None, False
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("## METRICS CLASS"):
                in_table = True
                continue
            if not in_table:
                continue
            if not line.strip() or line.startswith("#"):
                if header:
                    break
                continue
            fields = line.split("\t")
            if header is None:
                header = fields
            else:
                rows.append(dict(zip(header, fields)))
    return rows


def find_files(base, pattern):
    if not base or not os.path.isdir(base):
        return []
    return sorted(glob.glob(os.path.join(base, "**", pattern), recursive=True))


def read_tsv(path):
    with open(path) as fh:
        lines = [l for l in fh if l.strip()]
    if not lines:
        return []
    header = lines[0].rstrip("\n").lstrip("#").split("\t")
    return [dict(zip(header, l.rstrip("\n").split("\t"))) for l in lines[1:]]


LABEL_WORD = re.compile(r"(?<=_)(normal|tumor)(?=_|$)")


def check_names(samples):
    """Every sample whose name carries a tumor/normal word must match its samplesheet status; stop otherwise."""
    bad = []
    for s, info in sorted(samples.items()):
        words = LABEL_WORD.findall(s)
        if words and words[-1] != info["type"]:
            bad.append("%s (samplesheet: %s)" % (s, info["type"]))
    if bad:
        sys.exit("tumor/normal status does not match the sample name for %d samples; fix the samplesheet, "
                 "nothing is relabelled:\n  %s" % (len(bad), "\n  ".join(bad)))


def match_sample(name, samples):
    """Map a tool's sample name (e.g. somalier/GATK use the CRAM SM tag '<patient>_<sample>') to a sample."""
    if name in samples:
        return name
    hits = [s for s in samples if name.endswith("_" + s)]
    return max(hits, key=len) if hits else None


def pct(x):
    return None if x is None else 100.0 * x


# ---------------------------------------------------------------- collectors
def load_samplesheet(path):
    samples = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            samples[r["sample"]] = {
                "patient": r["patient"],
                "type": "tumor" if r.get("status", "0").strip() == "1" else "normal",
                "sheet_sex": {"XX": "female", "XY": "male"}.get(r.get("sex", "").strip(), "unknown"),
            }
    return samples


def collect_picard(base, samples, m):
    for s in samples:
        def one(suffix):
            hits = find_files(base, s + "." + suffix)
            return picard_rows(hits[0]) if hits else []

        rows = one("gc_bias.summary_metrics")
        if rows:
            r = rows[-1]
            m[s].update(GC_DROPOUT=num(r.get("GC_DROPOUT")), AT_DROPOUT=num(r.get("AT_DROPOUT")),
                        GC_NC_0_19=num(r.get("GC_NC_0_19")), GC_NC_20_39=num(r.get("GC_NC_20_39")),
                        GC_NC_40_59=num(r.get("GC_NC_40_59")), GC_NC_60_79=num(r.get("GC_NC_60_79")))
        rows = one("wgs_metrics")
        if rows:
            r = rows[0]
            m[s].update(MEAN_COVERAGE=num(r.get("MEAN_COVERAGE")), MEDIAN_COVERAGE=num(r.get("MEDIAN_COVERAGE")),
                        MAD_COVERAGE=num(r.get("MAD_COVERAGE")))
            for d in (1, 5, 10, 15, 20, 25, 30):
                m[s]["PCT_%dX" % d] = pct(num(r.get("PCT_%dX" % d)))
            m[s]["PCT_EXC_MAPQ"] = pct(num(r.get("PCT_EXC_MAPQ")))
        rows = one("alignment_summary_metrics")
        if rows:
            r = next((x for x in rows if x.get("CATEGORY") == "PAIR"), rows[-1])
            m[s].update(TOTAL_READS=num(r.get("TOTAL_READS")), PCT_ALIGNED=pct(num(r.get("PCT_PF_READS_ALIGNED"))),
                        PCT_CHIMERAS=pct(num(r.get("PCT_CHIMERAS"))), MISMATCH_RATE=pct(num(r.get("PF_MISMATCH_RATE"))))
        rows = one("insert_size_metrics")
        if rows:
            r = max(rows, key=lambda x: num(x.get("READ_PAIRS")) or 0)
            m[s]["MEDIAN_INSERT_SIZE"] = num(r.get("MEDIAN_INSERT_SIZE"))


def collect_markdup(base, samples, m):
    for s in samples:
        hits = [f for f in find_files(base, s + ".*metrics") if os.path.basename(f).startswith(s + ".")]
        if not hits:
            continue
        dup = exam = 0.0
        for r in picard_rows(hits[0]):
            dup += (num(r.get("UNPAIRED_READ_DUPLICATES")) or 0) + 2 * (num(r.get("READ_PAIR_DUPLICATES")) or 0)
            exam += (num(r.get("UNPAIRED_READS_EXAMINED")) or 0) + 2 * (num(r.get("READ_PAIRS_EXAMINED")) or 0)
        if exam:
            m[s]["PCT_DUPLICATION"] = 100.0 * dup / exam


def infer_sex(r):
    """somalier's own rule (it only applies it with --infer): ratio of X het to X hom-alt calls."""
    het, homalt, n = num(r.get("X_het")), num(r.get("X_hom_alt")), num(r.get("X_n"))
    if het is None or not homalt or not n or n <= 10:
        return "unknown"
    ratio = het / homalt
    return "male" if ratio < 0.05 else "female" if ratio > 0.4 else "unknown"


def collect_somalier(base, samples, m):
    sfile = find_files(base, "*.samples.tsv")
    pfile = find_files(base, "*.pairs.tsv")
    if sfile:
        for r in read_tsv(sfile[0]):
            s = match_sample(r.get("sample_id", ""), samples)
            if not s:
                continue
            charr = num(r.get("contamination_charr"))
            m[s]["CONTAM_CHARR"] = pct(charr)
            m[s]["GENETIC_SEX"] = infer_sex(r)
            dp, ydp = num(r.get("depth_mean")), num(r.get("Y_depth_mean"))
            m[s]["Y_DEPTH_RATIO"] = ydp / dp if dp and ydp is not None else None
    if pfile:
        for r in read_tsv(pfile[0]):
            a = match_sample(r.get("sample_a", ""), samples)
            b = match_sample(r.get("sample_b", ""), samples)
            rel = num(r.get("relatedness"))
            if not a or not b or a == b or rel is None:
                continue
            same = samples[a]["patient"] == samples[b]["patient"]
            for x, y in ((a, b), (b, a)):
                if same:
                    prev = m[x].get("PAIR_RELATEDNESS")
                    m[x]["PAIR_RELATEDNESS"] = rel if prev is None else min(prev, rel)
                elif rel > (m[x].get("MAX_UNRELATED_RELATEDNESS") or -1):
                    m[x]["MAX_UNRELATED_RELATEDNESS"] = rel
                    m[x]["MOST_RELATED_OTHER"] = y


def collect_gatk_contamination(base, samples, m):
    for s in samples:
        hits = find_files(base, s + ".contamination.table")
        rows = read_tsv(hits[0]) if hits else []
        if rows:
            m[s]["CONTAM_GATK"] = pct(num(rows[0].get("contamination")))
            m[s]["CONTAM_GATK_ERR"] = pct(num(rows[0].get("error")))


def collect_variant_calling(base, samples, m):
    for f in find_files(base, "*.purityploidy.txt"):
        tumor = match_sample(os.path.basename(f).split("_vs_")[0], samples)
        rows = read_tsv(f)
        if tumor and rows:
            m[tumor]["ASCAT_PURITY"] = num(rows[0].get("AberrantCellFraction"))
            m[tumor]["ASCAT_PLOIDY"] = num(rows[0].get("Ploidy"))


def add_pair_gap(samples, m):
    by_patient = {}
    for s, info in samples.items():
        by_patient.setdefault(info["patient"], {}).setdefault(info["type"], []).append(s)
    for groups in by_patient.values():
        for t in groups.get("tumor", []):
            for n in groups.get("normal", []):
                gaps = [abs(m[t][k] - m[n][k]) for k in ("GC_DROPOUT", "AT_DROPOUT")
                        if m[t].get(k) is not None and m[n].get(k) is not None]
                if gaps:
                    for s in (t, n):
                        m[s]["PAIR_DROPOUT_GAP"] = max(max(gaps), m[s].get("PAIR_DROPOUT_GAP") or 0)


# ---------------------------------------------------------------- grading
def rule_for(th, key, stype):
    rule = th.get(key, {})
    return rule.get(stype, rule) if isinstance(rule, dict) else {}


def fmt(v):
    if v is None:
        return "na"
    if isinstance(v, str):
        return v
    return "%.3g" % v if abs(v) < 1000 else "%.0f" % v


def grade(value, rule, label):
    """-> (grade, reason or None)"""
    if value is None:
        return "na", None
    for level in ("fail", "warn"):
        hi, lo = rule.get(level + "_above"), rule.get(level + "_below")
        if hi is not None and value > hi:
            return level, "%s %s > %s" % (label, fmt(value), fmt(hi))
        if lo is not None and value < lo:
            return level, "%s %s < %s" % (label, fmt(value), fmt(lo))
    return "pass", None


# check name -> list of (metric, threshold key, label)
CHECKS = [
    ("Coverage", [("MEAN_COVERAGE", "mean_coverage", "mean cov")]),
    ("GC bias", [("GC_DROPOUT", "gc_dropout", "GC dropout"), ("AT_DROPOUT", "at_dropout", "AT dropout"),
                 ("PAIR_DROPOUT_GAP", "pair_dropout_gap", "T/N dropout gap")]),
    ("Duplicates", [("PCT_DUPLICATION", "duplication", "%dup")]),
    ("Mapping", [("PCT_ALIGNED", "pct_aligned", "%aligned")]),
    ("Chimeras", [("PCT_CHIMERAS", "pct_chimeras", "%chimeric")]),
    ("Identity", [("PAIR_RELATEDNESS", "pair_relatedness", "T/N relatedness"),
                  ("MAX_UNRELATED_RELATEDNESS", "unrelated_relatedness", "relatedness to other patient")]),
    ("Contamination", [("CONTAM_GATK", "contamination", "GATK contamination %")]),
    ("Purity", [("ASCAT_PURITY", "purity", "ASCAT purity")]),
]


def grade_sample(s, info, vals, th):
    grades, reasons = {}, []
    for check, metrics in CHECKS:
        worst = "na"
        for metric, key, label in metrics:
            g, why = grade(vals.get(metric), rule_for(th, key, info["type"]), label)
            if metric == "MAX_UNRELATED_RELATEDNESS" and why:
                why += " (%s)" % vals.get("MOST_RELATED_OTHER")
            if metric == "ASCAT_PURITY" and info["type"] == "tumor" and not vals.get(metric):
                g, why = "warn", "no ASCAT fit"  # missing, or ASCAT's failure output (purity 0, ploidy 0)
            worst = max(worst, g, key=GRADES.index)
            if why:
                reasons.append(why)
        grades[check] = worst
    # sex: genetic (somalier X heterozygosity) vs samplesheet. Tumors only warn: X LOH can make a
    # female tumor look male.
    gs, ss = vals.get("GENETIC_SEX"), info["sheet_sex"]
    if not gs or gs == "unknown" or ss == "unknown":
        grades["Sex"] = "na"
    elif gs == ss:
        grades["Sex"] = "pass"
    else:
        grades["Sex"] = "fail" if info["type"] == "normal" else "warn"
        reasons.append("genetic sex %s, samplesheet %s" % (gs, ss))
    overall = max(grades.values(), key=GRADES.index)
    return grades, overall, reasons


# ---------------------------------------------------------------- output
METRIC_COLS = [  # (key, title, description, suffix)
    ("MEAN_COVERAGE", "Mean cov", "Picard mean coverage (graded; autosomes, MAPQ>=20, BQ>=20, no duplicates)", "X"),
    ("MEDIAN_COVERAGE", "Median cov", "Picard median coverage (same filters)", "X"),
    ("PCT_10X", "%>=10X", "% of autosomal bases at >=10x", "%"),
    ("PCT_20X", "%>=20X", "% of autosomal bases at >=20x", "%"),
    ("PCT_30X", "%>=30X", "% of autosomal bases at >=30x", "%"),
    ("GC_DROPOUT", "GC dropout", "Picard GC_DROPOUT (reads missing from GC-rich windows)", ""),
    ("AT_DROPOUT", "AT dropout", "Picard AT_DROPOUT (reads missing from AT-rich windows)", ""),
    ("GC_NC_60_79", "Cov 60-79% GC", "Normalized coverage in 60-79% GC windows (1 = average)", ""),
    ("PAIR_DROPOUT_GAP", "T/N gap", "Largest tumor-vs-normal difference in GC or AT dropout", ""),
    ("PCT_DUPLICATION", "% dup", "MarkDuplicates duplicate rate", "%"),
    ("PCT_ALIGNED", "% aligned", "Picard PCT_PF_READS_ALIGNED", "%"),
    ("PCT_CHIMERAS", "% chimeric", "Picard PCT_CHIMERAS (mates on different chromosomes or >100 kb apart)", "%"),
    ("MEDIAN_INSERT_SIZE", "Insert size", "Picard median insert size", " bp"),
    ("PAIR_RELATEDNESS", "T/N relatedness", "somalier relatedness to the same patient's other sample", ""),
    ("MAX_UNRELATED_RELATEDNESS", "Max other", "Highest somalier relatedness to another patient", ""),
    ("GENETIC_SEX", "Genetic sex", "From X-chromosome heterozygosity (somalier sites)", ""),
    ("CONTAM_GATK", "GATK contam %", "GATK CalculateContamination (graded): tumors against their matched normal, normals on their own", "%"),
    ("CONTAM_CHARR", "CHARR %", "somalier CHARR (not graded: reads ~15% for clean samples in this data)", "%"),
    ("ASCAT_PURITY", "Purity", "ASCAT aberrant cell fraction (tumors)", ""),
    ("ASCAT_PLOIDY", "Ploidy", "ASCAT ploidy (tumors)", ""),
]
CHECK_NAMES = [c for c, _ in CHECKS] + ["Sex"]


def yaml_header(meta):
    # MultiQC reads the commented header as YAML; JSON is valid YAML, one line per key.
    return "".join("# %s: %s\n" % (k, json.dumps(v)) for k, v in meta.items())


def write_outputs(outdir, samples, m, results, th):
    os.makedirs(outdir, exist_ok=True)
    order = sorted(samples, key=lambda s: (samples[s]["patient"], samples[s]["type"] != "normal", s))

    with open(os.path.join(outdir, "qc_summary.tsv"), "w") as fh:
        cols = ["sample", "patient", "type", "overall"] + CHECK_NAMES + [c[0] for c in METRIC_COLS] + ["reasons"]
        fh.write("\t".join(cols) + "\n")
        for s in order:
            grades, overall, reasons = results[s]
            row = [s, samples[s]["patient"], samples[s]["type"], overall] + [grades[c] for c in CHECK_NAMES]
            row += [fmt(m[s].get(c[0])) for c in METRIC_COLS] + ["; ".join(reasons)]
            fh.write("\t".join(row) + "\n")

    headers = {"Type": {"scale": False}, "Overall": {"scale": False}, "Reasons": {"scale": False}}
    headers.update({c: {"scale": False} for c in CHECK_NAMES})
    with open(os.path.join(outdir, "qc_verdict_mqc.tsv"), "w") as fh:
        fh.write(yaml_header({
            "id": "qc_verdict", "section_name": "QC verdict",
            "description": "Pass / warn / fail per sample and per check. Thresholds are listed in the QC thresholds "
                           "section; 'na' means the input was not available. Reasons name each value that crossed a threshold.",
            "plot_type": "table",
            "pconfig": {"id": "qc_verdict_table", "title": "QC verdict", "col1_header": "Sample", "sort_rows": False},
            "headers": headers}))
        fh.write("\t".join(["Sample", "Type", "Overall"] + CHECK_NAMES + ["Reasons"]) + "\n")
        for s in order:
            grades, overall, reasons = results[s]
            fh.write("\t".join([s, samples[s]["type"], overall] + [grades[c] for c in CHECK_NAMES]
                               + ["; ".join(reasons) or "-"]) + "\n")

    mheaders = {}
    for key, title, desc, suffix in METRIC_COLS:
        h = {"title": title, "description": desc, "scale": False}
        if suffix:
            h["suffix"] = suffix
        if key != "GENETIC_SEX":
            h["format"] = "{:,.2f}"
        mheaders[key] = h
    with open(os.path.join(outdir, "qc_metrics_mqc.tsv"), "w") as fh:
        fh.write(yaml_header({
            "id": "qc_metrics", "section_name": "QC metrics",
            "description": "The values behind the QC verdict, one row per sample.",
            "plot_type": "table",
            "pconfig": {"id": "qc_metrics_table", "title": "QC metrics", "col1_header": "Sample", "sort_rows": False},
            "headers": mheaders}))
        fh.write("\t".join(["Sample"] + [c[0] for c in METRIC_COLS]) + "\n")
        for s in order:
            vals = []
            for c in METRIC_COLS:
                v = m[s].get(c[0])
                vals.append("" if v is None else v if isinstance(v, str) else "%.6g" % v)
            fh.write("\t".join([s] + vals) + "\n")

    rows = []
    for key, rule in th.items():
        if key.startswith("_") or not isinstance(rule, dict):
            continue
        note = rule.get("_note", "")
        for stype in ("normal", "tumor", None):
            r = rule.get(stype, None) if stype else rule
            if not isinstance(r, dict) or (stype is None and ("normal" in rule or "tumor" in rule)):
                continue
            warn = ", ".join("%s %s" % ({"warn_above": ">", "warn_below": "<"}[k], fmt(v))
                             for k, v in r.items() if k.startswith("warn"))
            fail = ", ".join("%s %s" % ({"fail_above": ">", "fail_below": "<"}[k], fmt(v))
                             for k, v in r.items() if k.startswith("fail"))
            rows.append("<tr><td><code>%s</code>%s</td><td>%s</td><td>%s</td><td>%s</td></tr>" % (
                html.escape(key), " (%s)" % stype if stype else "", html.escape(warn or "-"),
                html.escape(fail or "-"), html.escape(note)))
    with open(os.path.join(outdir, "qc_thresholds_mqc.html"), "w") as fh:
        fh.write("<!--\nid: 'qc_thresholds'\nsection_name: 'QC thresholds'\n"
                 "description: 'Thresholds from qc_thresholds.json used for the QC verdict. Sex: a genetic/samplesheet "
                 "mismatch fails a normal and warns a tumor (X loss of heterozygosity can make a female tumor look male).'\n-->\n")
        fh.write("<table class='table table-condensed'><thead><tr><th>Metric</th><th>Warn</th><th>Fail</th>"
                 "<th>Notes</th></tr></thead><tbody>\n%s\n</tbody></table>\n" % "\n".join(rows))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--thresholds", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--picard")
    ap.add_argument("--markdup")
    ap.add_argument("--somalier")
    ap.add_argument("--contamination")
    ap.add_argument("--gatk-contam")
    a = ap.parse_args()

    samples = load_samplesheet(a.samplesheet)
    check_names(samples)
    with open(a.thresholds) as fh:
        th = json.load(fh)
    m = {s: {} for s in samples}
    collect_picard(a.picard, samples, m)
    collect_markdup(a.markdup, samples, m)
    collect_somalier(a.somalier, samples, m)
    collect_gatk_contamination(a.gatk_contam, samples, m)
    collect_variant_calling(a.contamination, samples, m)
    add_pair_gap(samples, m)
    results = {s: grade_sample(s, samples[s], m[s], th) for s in samples}
    write_outputs(a.outdir, samples, m, results, th)

    found = {k for v in m.values() for k in v}
    for label, key in [("Picard GC bias", "GC_DROPOUT"), ("Picard WGS metrics", "MEDIAN_COVERAGE"),
                       ("Picard alignment", "PCT_ALIGNED"), ("MarkDuplicates", "PCT_DUPLICATION"),
                       ("somalier", "PAIR_RELATEDNESS"), ("GATK contamination", "CONTAM_GATK"), ("ASCAT", "ASCAT_PLOIDY")]:
        n = sum(1 for v in m.values() if v.get(key) is not None)
        print("%-20s %d/%d samples" % (label, n, len(samples)), file=sys.stderr)
    counts = {g: sum(1 for r in results.values() if r[1] == g) for g in GRADES}
    print("overall: %d pass, %d warn, %d fail, %d na" % (counts["pass"], counts["warn"], counts["fail"], counts["na"]),
          file=sys.stderr)


if __name__ == "__main__":
    main()
