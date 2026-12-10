#!/usr/bin/env python3
"""TP53 check: why are there no TP53 mutations in the consensus calls? Tables from the raw extracts that
tp53_check.sbatch writes per pair (bcftools query output); Python 3.6+, standard library only.

    python3 tp53_check.py tin --tumor T --normal N  < mutect2 genome-wide query   > <pair>/tin.tsv
    python3 tp53_check.py summary --pairs pairs.tsv --dir <out> --prefix <batch>_tp53

tin      tumor DNA in the normal, genome-wide, from Mutect2's SNV records (any FILTER). Sites: FILTER is PASS or
         only normal_artifact, tumor depth >= 15 and VAF >= 0.2, normal depth >= 15. A clean normal has ~0 alt reads
         there; tin_ratio = pooled normal VAF / pooled tumor VAF ~ (tumor-cell fraction in the normal) / purity.
summary  per pair: TP53 records from Mutect2 (with FILTER and protein change) and Strelka2, read counts from the
         CRAM pileup, coverage of the TP53 coding sequence, and a verdict.
"""
import argparse
import os
import sys

GENE = ("chr17", 7661779, 7687546)   # TP53 incl. UTRs, hg38
# coding exons of the canonical transcript ENST00000269305 (1,182 bp, 393 aa + stop), hg38, 1-based inclusive
CDS = [(7669609, 7669690), (7670609, 7670715), (7673535, 7673608), (7673701, 7673837), (7674181, 7674290),
       (7674859, 7674971), (7675053, 7675236), (7675994, 7676272), (7676382, 7676403), (7676521, 7676594)]
CDS_BP = sum(e - s + 1 for s, e in CDS)
SPLICE = 2   # bases into the intron next to each coding exon
KNOWN_GERMLINE = {(7676154, "G", "C")}   # P72R (rs1042522), common inherited polymorphism


def region(pos, ref):
    """CDS / splice / other (intron, UTR) for a variant starting at pos with reference allele ref"""
    start, end = pos, pos + max(len(ref), 1) - 1
    for s, e in CDS:
        if start <= e and end >= s:
            return "CDS"
    for s, e in CDS:
        if start <= e + SPLICE and end >= s - SPLICE:
            return "splice"
    return "other"


def ints(x):
    try:
        return [int(v) for v in x.split(",")]
    except ValueError:
        return []


def by_sample(fields):
    """['NAME=1,2', ...] -> {'NAME': '1,2'}"""
    out = {}
    for f in fields:
        k, _, v = f.partition("=")
        out[k] = v
    return out


def vaf(alt, depth):
    return alt / depth if depth else 0.0


# ------------------------------------------------------------------ tin
def cmd_tin(a):
    n_sites = n_alt2 = 0
    t_alt = t_dp = n_alt = n_dp = 0
    n_pass = n_na_only = n_na_any = 0
    for line in sys.stdin:
        x = line.rstrip("\n").split("\t")
        if len(x) < 7:
            continue
        ref, alt, filt = x[2], x[3], x[4]
        if len(ref) != 1 or len(alt) != 1:
            continue   # SNVs only
        filters = filt.split(";")
        if filt == "PASS":
            n_pass += 1
        if "normal_artifact" in filters:
            n_na_any += 1
            if filters == ["normal_artifact"]:
                n_na_only += 1
        if filt not in ("PASS", "normal_artifact"):
            continue
        s = by_sample(x[5:])
        ta, na = ints(s.get(a.tumor, "")), ints(s.get(a.normal, ""))
        if len(ta) < 2 or len(na) < 2:
            continue
        td, nd = sum(ta), sum(na)
        if td < 15 or nd < 15 or vaf(ta[1], td) < 0.2:
            continue
        n_sites += 1
        n_alt2 += na[1] >= 2
        t_alt += ta[1]; t_dp += td; n_alt += na[1]; n_dp += nd
    ratio = vaf(n_alt, n_dp) / vaf(t_alt, t_dp) if t_alt else 0.0
    print("genome_m2_snv_pass\tgenome_m2_snv_normal_artifact_only\tgenome_m2_snv_normal_artifact_any\t"
          "tin_sites\ttin_frac_normal_alt_ge2\ttin_ratio")
    print("%d\t%d\t%d\t%d\t%.4f\t%.4f" % (n_pass, n_na_only, n_na_any, n_sites,
                                         n_alt2 / n_sites if n_sites else 0.0, ratio))


# ------------------------------------------------------------------ summary
def csq_fields(path):
    if not os.path.isfile(path):
        return []
    with open(path) as f:
        for line in f:
            if "ID=CSQ" in line and "Format: " in line:
                return line.split("Format: ")[1].split('"')[0].strip().split("|")
    return []


def protein_change(csq, fmt):
    """TP53 protein change from VEP's CSQ (canonical transcript first); HGVSp, else Amino_acids + Protein_position"""
    if not csq or not fmt or csq == ".":
        return "", ""
    ix = {k: i for i, k in enumerate(fmt)}
    best = None
    for entry in csq.split(","):
        e = entry.split("|")
        if len(e) != len(fmt) or e[ix.get("SYMBOL", 0)] != "TP53":
            continue
        if best is None or ("CANONICAL" in ix and e[ix["CANONICAL"]] == "YES"):
            best = e
    if best is None:
        return "", ""
    cons = best[ix["Consequence"]] if "Consequence" in ix else ""
    hp = best[ix["HGVSp"]].split(":")[-1] if "HGVSp" in ix else ""
    if not hp and "Amino_acids" in ix and "Protein_position" in ix and best[ix["Amino_acids"]]:
        aa = best[ix["Amino_acids"]].split("/")
        hp = "p." + aa[0] + best[ix["Protein_position"]] + (aa[1] if len(aa) > 1 else "")
    return hp, cons


def read_rows(path):
    if not os.path.isfile(path):
        return None
    with open(path) as f:
        return [l.rstrip("\n").split("\t") for l in f if l.strip()]


def strelka_counts(ref, alt, fmt):
    """tier-1 ref/alt counts from Strelka2's SNV (AU,CU,GU,TU) or indel (TAR,TIR) fields, given as 'a,b;c,d;...'"""
    parts = fmt.split(";")
    if len(parts) == 4 and len(ref) == 1 and len(alt) == 1:   # SNV: AU;CU;GU;TU
        base = dict(zip("ACGT", (ints(p) for p in parts)))
        r, x = base.get(ref, []), base.get(alt, [])
        return (r[0] if r else 0), (x[0] if x else 0)
    if len(parts) == 2:   # indel: TAR;TIR
        r, x = ints(parts[0]), ints(parts[1])
        return (r[0] if r else 0), (x[0] if x else 0)
    return 0, 0


def cds_depth(path, cds_pos):
    """mean depth over the coding sequence (tumor, normal) from a pileup extract; NA if the file is missing"""
    rows = read_rows(path)
    if rows is None:
        return "NA", "NA"
    dt, dn = {}, {}
    for x in rows:
        if len(x) < 6:
            continue
        pos, ref, alts = int(x[1]), x[2], x[3].split(",")
        if any(al != "<*>" and len(al) != len(ref) for al in alts):
            continue   # indel records repeat the position
        dt[pos] = max(dt.get(pos, 0), sum(ints(x[4])))
        dn[pos] = max(dn.get(pos, 0), sum(ints(x[5])))
    return ("%.1f" % (sum(dt.get(p, 0) for p in cds_pos) / CDS_BP), "%.1f" % (sum(dn.get(p, 0) for p in cds_pos) / CDS_BP))


def cmd_summary(a):
    pairs = [l.rstrip("\n").split("\t") for l in open(a.pairs) if l.strip()]
    callers, pile_out, summ = [], [], []
    for pair, tumor, normal in pairs:
        d = os.path.join(a.dir, pair)
        fmt = csq_fields(os.path.join(d, "m2_csq_header.txt"))
        row = {"pair": pair, "tumor": tumor, "normal": normal}

        # Mutect2 records in TP53 (any FILTER); sample names as written in the VCF (##tumor_sample/##normal_sample)
        sm = read_rows(os.path.join(d, "m2_samples.tsv"))
        m2_t, m2_n = (sm[0][0], sm[0][1]) if sm and len(sm[0]) >= 2 else (tumor, normal)
        m2 = read_rows(os.path.join(d, "m2_tp53.tsv"))
        m2_hits = []
        for x in m2 or []:
            if len(x) < 6:
                continue
            chrom, pos, ref, alt, filt, csq = x[0], int(x[1]), x[2], x[3], x[4], x[5]
            s = by_sample(x[6:])
            ta, na = ints(s.get(m2_t, "")), ints(s.get(m2_n, ""))
            hp, cons = protein_change(csq, fmt)
            reg = region(pos, ref)
            rec = dict(pair=pair, caller="mutect2", chrom=chrom, pos=pos, ref=ref, alt=alt, filter=filt, region=reg,
                       protein=hp, consequence=cons,
                       t_ref=ta[0] if ta else "", t_alt=ta[1] if len(ta) > 1 else "",
                       n_ref=na[0] if na else "", n_alt=na[1] if len(na) > 1 else "")
            callers.append(rec)
            if reg != "other":
                m2_hits.append(rec)

        # Strelka2 records in TP53 (any FILTER); query output: CHROM POS REF ALT FILTER NORMAL=... TUMOR=...
        st = read_rows(os.path.join(d, "strelka_tp53.tsv"))
        st_hits = []
        for x in st or []:
            if len(x) < 7:
                continue
            chrom, pos, ref, alt, filt = x[0], int(x[1]), x[2], x[3], x[4]
            s = by_sample(x[5:])
            tr, tx = strelka_counts(ref, alt, s.get("TUMOR", ""))
            nr, nx = strelka_counts(ref, alt, s.get("NORMAL", ""))
            reg = region(pos, ref)
            rec = dict(pair=pair, caller="strelka2", chrom=chrom, pos=pos, ref=ref, alt=alt, filter=filt, region=reg,
                       protein="", consequence="", t_ref=tr, t_alt=tx, n_ref=nr, n_alt=nx)
            callers.append(rec)
            if reg != "other":
                st_hits.append(rec)

        # pileup of both CRAMs over the gene: CHROM POS REF ALT AD_tumor AD_normal
        pl = read_rows(os.path.join(d, "pileup_tp53.tsv"))
        depth_t, depth_n, cands = {}, {}, []
        for x in pl or []:
            if len(x) < 6:
                continue
            pos, ref, alts = int(x[1]), x[2], x[3].split(",")
            ta, na = ints(x[4]), ints(x[5])
            td, nd = sum(ta), sum(na)
            real = [i for i, al in enumerate(alts) if al != "<*>"]
            indel = any(len(alts[i]) != len(ref) for i in real)
            if not indel:   # depth from the base record (indel records repeat the position)
                depth_t[pos] = max(depth_t.get(pos, 0), td)
                depth_n[pos] = max(depth_n.get(pos, 0), nd)
            for i in real:
                tx = ta[i + 1] if len(ta) > i + 1 else 0
                nx = na[i + 1] if len(na) > i + 1 else 0
                if (tx >= 3 and vaf(tx, td) >= 0.05) or (nx >= 3 and vaf(nx, nd) >= 0.05):
                    nv = vaf(nx, nd)
                    if (pos, ref, alts[i]) in KNOWN_GERMLINE or nv >= 0.3:
                        kind = "germline-like"
                    elif nd < 8:
                        kind = "normal too shallow"
                    else:
                        kind = "tumor only" if nx == 0 else "also in normal"
                    cands.append(dict(pair=pair, chrom=x[0], pos=pos, ref=ref, alt=alts[i], region=region(pos, ref),
                                      t_depth=td, t_alt=tx, t_vaf="%.3f" % vaf(tx, td),
                                      n_depth=nd, n_alt=nx, n_vaf="%.3f" % nv, kind=kind))
        pile_out.extend(cands)
        cds_pos = [p for s, e in CDS for p in range(s, e + 1)]
        row["tp53_cds_depth_tumor"] = "%.1f" % (sum(depth_t.get(p, 0) for p in cds_pos) / CDS_BP) if pl is not None else "NA"
        row["tp53_cds_depth_normal"] = "%.1f" % (sum(depth_n.get(p, 0) for p in cds_pos) / CDS_BP) if pl is not None else "NA"
        row["tp53_cds_bp_tumor_lt10x"] = sum(depth_t.get(p, 0) < 10 for p in cds_pos) if pl is not None else "NA"
        for setting in ("strict", "orphans", "permissive"):   # CDS depth under each pileup setting
            dt, dn = cds_depth(os.path.join(d, "pileup_tp53.%s.tsv" % setting), cds_pos)
            row["cds_depth_%s_tumor" % setting], row["cds_depth_%s_normal" % setting] = dt, dn

        def fmt_call(r):
            return "%d %s>%s %s %s T%s/%s N%s/%s" % (r["pos"], r["ref"], r["alt"], r["protein"] or r["region"], r["filter"],
                                                    r["t_alt"], (r["t_ref"] or 0) + (r["t_alt"] or 0) if r["t_ref"] != "" else "",
                                                    r["n_alt"], (r["n_ref"] or 0) + (r["n_alt"] or 0) if r["n_ref"] != "" else "")
        row["mutect2_coding_calls"] = ("; ".join(fmt_call(r) for r in m2_hits) or "none") if m2 is not None else "not available"
        row["strelka2_coding_calls"] = ("; ".join(fmt_call(r) for r in st_hits) or "none") if st is not None else "not available"
        som = [c for c in cands if c["region"] != "other" and c["kind"] != "germline-like" and c["t_alt"] >= 3]
        som.sort(key=lambda c: -float(c["t_vaf"]))
        row["reads_coding_candidates"] = ("; ".join(
            "%d %s>%s %s T%d/%d N%d/%d" % (c["pos"], c["ref"], c["alt"], c["kind"], c["t_alt"], c["t_depth"], c["n_alt"], c["n_depth"])
            for c in som) or "none") if pl is not None else "file missing"

        tin = read_rows(os.path.join(d, "tin.tsv"))
        if tin and len(tin) >= 2:
            row.update(dict(zip(tin[0], tin[1])))

        # verdict (coding/splice only; germline-like read evidence ignored)
        passed = [r for r in m2_hits if r["filter"] == "PASS"]
        if passed:
            v = "Mutect2 PASS; not in consensus (Strelka2: %s)" % (",".join(sorted({r["filter"] for r in st_hits})) or "no record")
        elif m2_hits:
            v = "Mutect2 filtered: " + ",".join(sorted({f for r in m2_hits for f in r["filter"].split(";")}))
        elif [c for c in som if float(c["t_vaf"]) >= 0.1]:
            c = [c for c in som if float(c["t_vaf"]) >= 0.1][0]
            v = "in reads, %s (T %d/%d, N %d/%d)%s" % (c["kind"], c["t_alt"], c["t_depth"], c["n_alt"], c["n_depth"],
                                                     ", no Mutect2 record" if m2 is not None else "")
        elif pl is not None and float(row["tp53_cds_depth_tumor"]) < 8:
            v = "low TP53 coverage in tumor"
        elif pl is None:
            v = "no pileup"
        else:
            v = "no TP53 coding mutation in reads"
        row["verdict"] = v
        summ.append(row)

    ccols = ["pair", "caller", "chrom", "pos", "ref", "alt", "region", "protein", "consequence", "filter",
             "t_ref", "t_alt", "n_ref", "n_alt"]
    pcols = ["pair", "chrom", "pos", "ref", "alt", "region", "kind", "t_depth", "t_alt", "t_vaf", "n_depth", "n_alt", "n_vaf"]
    scols = ["pair", "tumor", "normal", "verdict", "mutect2_coding_calls", "strelka2_coding_calls", "reads_coding_candidates",
             "tp53_cds_depth_tumor", "tp53_cds_depth_normal", "tp53_cds_bp_tumor_lt10x",
             "cds_depth_strict_tumor", "cds_depth_strict_normal", "cds_depth_orphans_tumor", "cds_depth_orphans_normal",
             "cds_depth_permissive_tumor", "cds_depth_permissive_normal", "genome_m2_snv_pass",
             "genome_m2_snv_normal_artifact_only", "genome_m2_snv_normal_artifact_any", "tin_sites",
             "tin_frac_normal_alt_ge2", "tin_ratio"]
    for name, cols, rows in (("callers", ccols, callers), ("pileup", pcols, pile_out), ("summary", scols, summ)):
        with open("%s_%s.tsv" % (a.prefix, name), "w") as o:
            o.write("\t".join(cols) + "\n")
            for r in rows:
                o.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    print("pair\tverdict\ttin_ratio\tTP53 CDS depth T/N: strict | orphans | permissive")
    for r in summ:
        print("%s\t%s\t%s\t%s/%s | %s/%s | %s/%s" % (r["pair"], r["verdict"], r.get("tin_ratio", "NA"),
              r["cds_depth_strict_tumor"], r["cds_depth_strict_normal"], r["cds_depth_orphans_tumor"],
              r["cds_depth_orphans_normal"], r["cds_depth_permissive_tumor"], r["cds_depth_permissive_normal"]))
    tally = {}
    for r in summ:
        k = r["verdict"].split(" (")[0]
        tally[k] = tally.get(k, 0) + 1
    print("\nverdicts: " + "; ".join("%d %s" % (n, k) for k, n in sorted(tally.items(), key=lambda kv: -kv[1])))


# ------------------------------------------------------------------ lowsupport
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def cdna_pos(pos):
    """c. position of a coding base (TP53 is on the minus strand: c.1 is the highest coordinate), else None"""
    n = 0
    for s, e in sorted(CDS, reverse=True):
        if s <= pos <= e:
            return n + (e - pos) + 1
        n += e - s + 1
    return None


def hgvsc(pos, ref, alt):
    """c. notation for an SNV in the coding sequence (strand-flipped); '' for indels and non-coding"""
    c = cdna_pos(pos)
    if c is None or len(ref) != 1 or len(alt) != 1:
        return ""
    return "c.%d%s>%s" % (c, COMP.get(ref, "N"), COMP.get(alt, "N"))


def cmd_lowsupport(a):
    """TP53 coding/splice mutations that the consensus misses but the data support weakly: tumor alt reads >= MIN_T_ALT,
    no alt read in the normal, not a known germline polymorphism, and not a confirmed call (Mutect2 PASS and Strelka2
    PASS at the same allele would already be in the consensus). Sources: any Mutect2/Strelka2 record (any FILTER) and
    the read-level candidates; one row per pair x allele, evidence from every source listed."""
    def rows(path):
        with open(path) as f:
            hdr = f.readline().rstrip("\n").split("\t")
            return [dict(zip(hdr, l.rstrip("\n").split("\t"))) for l in f if l.strip()]

    def num(x):
        try:
            return int(x)
        except (TypeError, ValueError):
            return None

    sites = {}
    def add(pair, pos, ref, alt, src, t_alt, t_depth, n_alt, n_depth, protein="", consequence=""):
        k = (pair, pos, ref, alt)
        s = sites.setdefault(k, dict(pair=pair, pos=pos, ref=ref, alt=alt, sources=[], protein="", consequence="",
                                     t_alt=-1, t_depth=0, n_alt=0, n_depth=0, m2_pass=False, st_pass=False))
        s["sources"].append(src)
        if protein and not s["protein"]:
            s["protein"], s["consequence"] = protein, consequence
        if t_alt is not None and t_alt > s["t_alt"]:   # report the source with the most tumor alt reads
            s.update(t_alt=t_alt, t_depth=t_depth or 0)
        s["n_alt"] = max(s["n_alt"], n_alt or 0)
        s["n_depth"] = max(s["n_depth"], n_depth or 0)

    for r in rows(a.callers):
        if r["region"] == "other":
            continue
        ta, tr, na, nr = num(r["t_alt"]), num(r["t_ref"]), num(r["n_alt"]), num(r["n_ref"])
        name = "Mutect2" if r["caller"] == "mutect2" else "Strelka2"
        add(r["pair"], int(r["pos"]), r["ref"], r["alt"], "%s %s" % (name, r["filter"]), ta,
            (ta or 0) + (tr or 0), na, (na or 0) + (nr or 0), r.get("protein", ""), r.get("consequence", ""))
        if r["filter"] == "PASS":
            sites[(r["pair"], int(r["pos"]), r["ref"], r["alt"])]["m2_pass" if name == "Mutect2" else "st_pass"] = True
    for r in rows(a.pileup):
        if r["region"] == "other" or r["kind"] == "germline-like":
            continue
        add(r["pair"], int(r["pos"]), r["ref"], r["alt"], "reads (%s)" % r["kind"], num(r["t_alt"]), num(r["t_depth"]),
            num(r["n_alt"]), num(r["n_depth"]))

    cols = ["patient", "pair", "gene", "chrom", "pos", "ref", "alt", "region", "hgvsc", "protein", "consequence",
            "t_alt", "t_depth", "n_alt", "n_depth", "evidence"]
    out, n_drop = [], 0
    for s in sorted(sites.values(), key=lambda s: (s["pair"], s["pos"])):
        keep = (s["t_alt"] >= a.min_t_alt and s["n_alt"] == 0 and (s["pos"], s["ref"], s["alt"]) not in KNOWN_GERMLINE
                and not (s["m2_pass"] and s["st_pass"]))
        if not keep:
            n_drop += 1
            continue
        out.append(dict(patient=s["pair"].split("_tumor")[0], pair=s["pair"], gene="TP53", chrom=GENE[0], pos=s["pos"],
                        ref=s["ref"], alt=s["alt"], region=region(s["pos"], s["ref"]), hgvsc=hgvsc(s["pos"], s["ref"], s["alt"]),
                        protein=s["protein"], consequence=s["consequence"], t_alt=s["t_alt"], t_depth=s["t_depth"],
                        n_alt=s["n_alt"], n_depth=s["n_depth"], evidence="; ".join(dict.fromkeys(s["sources"]))))
    with open(a.out, "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in out:
            o.write("\t".join(str(r[c]) for c in cols) + "\n")
    print("low-support TP53 mutations: %d in %d tumors (%d other candidates dropped: < %d tumor alt reads, alt reads "
          "in the normal, known germline, or confirmed by both callers) -> %s"
          % (len(out), len({r["pair"] for r in out}), n_drop, a.min_t_alt, a.out))
    for r in out:
        print("  %s\t%s %d %s>%s\t%s\t%s\tT %d/%d N %d/%d\t%s" % (r["patient"], r["chrom"], r["pos"], r["ref"], r["alt"],
              r["hgvsc"] or r["region"], r["protein"] or "-", r["t_alt"], r["t_depth"], r["n_alt"], r["n_depth"], r["evidence"]))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd")
    t = sub.add_parser("tin"); t.add_argument("--tumor", required=True); t.add_argument("--normal", required=True)
    s = sub.add_parser("summary"); s.add_argument("--pairs", required=True); s.add_argument("--dir", required=True)
    s.add_argument("--prefix", required=True)
    w = sub.add_parser("lowsupport"); w.add_argument("--callers", required=True); w.add_argument("--pileup", required=True)
    w.add_argument("--out", required=True); w.add_argument("--min-t-alt", dest="min_t_alt", type=int, default=2)
    a = p.parse_args()
    if a.cmd == "tin":
        cmd_tin(a)
    elif a.cmd == "summary":
        cmd_summary(a)
    elif a.cmd == "lowsupport":
        cmd_lowsupport(a)
    else:
        p.print_help(); sys.exit(1)


if __name__ == "__main__":
    main()
