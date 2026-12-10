#!/usr/bin/env python3
"""Callable genome size per tumor/normal pair: the TMB denominator.

    python3 callable_mb.py --pairs pairs.tsv --mosdepth-dir <batch>/reports/mosdepth \
        --intervals wgs_calling_regions_noseconds.hg38.bed --out callable_mb.tsv [--thresholds 10:6,14:8]

Callable = bases inside sarek's calling intervals on chr1-22 and X (the same chromosomes the TMB numerator counts)
where the tumor has >= T and the normal >= N reads. The first threshold pair is the main one (column callable_mb);
every pair gets its own column callable_mb_t<T>n<N>.
  10:6  default: at ~20x WGS, the depth where Mutect2/Strelka2 still call a clonal heterozygous variant reliably
  14:8  the MuTect/TCGA "covered" definition (built for ~100x exomes; strict at 20x), for comparison
Depth comes from sarek's mosdepth windows (reports/mosdepth/<sample>/<sample>.recal.regions.bed.gz, mean depth
per 500 bp window; sarek runs mosdepth with --by 500), so a window counts as callable or not as a whole. Tumor and
normal windows must be identical (they are when both come from the same sarek run).

Output columns: pair, patient, tumor, normal, calling_mb (intervals on chr1-22,X: 2,900 Mb for GATK.GRCh38),
callable_mb, callable_mb_t*n*, callable_frac, tumor_mean_depth, normal_mean_depth (over calling bases).
Python 3.6+, standard library only.
"""
import argparse
import csv
import gzip
import os
import sys

CHROMS = ["chr%d" % i for i in range(1, 23)] + ["chrX"]


def read_intervals(path):
    iv = {}
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser", "@")):
                continue
            c, s, e = line.split("\t")[:3]
            if c in CHROMS:
                iv.setdefault(c, []).append((int(s), int(e)))
    for c in iv:
        iv[c].sort()
        merged = []
        for s, e in iv[c]:
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        iv[c] = merged
    return iv


def regions_file(mdir, sample):
    for name in ("%s.recal.regions.bed.gz" % sample, "%s.md.regions.bed.gz" % sample):
        p = os.path.join(mdir, sample, name)
        if os.path.isfile(p):
            return p
    return None


def windows(path):
    with gzip.open(path, "rt") as f:
        for line in f:
            x = line.rstrip("\n").split("\t")
            yield x[0], int(x[1]), int(x[2]), float(x[-1])


def one_pair(tfile, nfile, iv, thresholds):
    calling = 0
    callable_bp = [0] * len(thresholds)
    tsum = nsum = 0.0
    cur_chrom, ivs, k = None, [], 0
    for (tc, ts, te, td), (nc, ns, ne, nd) in zip_strict(windows(tfile), windows(nfile)):
        if (tc, ts, te) != (nc, ns, ne):
            raise SystemExit("tumor and normal mosdepth windows differ at %s:%d / %s:%d" % (tc, ts, nc, ns))
        if tc != cur_chrom:
            cur_chrom, ivs, k = tc, iv.get(tc, []), 0
        if not ivs:
            continue
        while k < len(ivs) and ivs[k][1] <= ts:   # windows are sorted within a chromosome
            k += 1
        ov, j = 0, k
        while j < len(ivs) and ivs[j][0] < te:
            ov += min(te, ivs[j][1]) - max(ts, ivs[j][0])
            j += 1
        if ov <= 0:
            continue
        calling += ov
        tsum += td * ov
        nsum += nd * ov
        for i, (tmin, nmin) in enumerate(thresholds):
            if td >= tmin and nd >= nmin:
                callable_bp[i] += ov
    return calling, callable_bp, tsum, nsum


def zip_strict(a, b):
    sentinel = object()
    while True:
        x, y = next(a, sentinel), next(b, sentinel)
        if x is sentinel and y is sentinel:
            return
        if x is sentinel or y is sentinel:
            raise SystemExit("tumor and normal mosdepth files have different numbers of windows")
        yield x, y


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pairs", required=True, help="pairs.tsv: pair, patient, tumor, normal")
    p.add_argument("--mosdepth-dir", required=True)
    p.add_argument("--intervals", required=True, help="sarek calling intervals BED")
    p.add_argument("--out", required=True)
    p.add_argument("--thresholds", default="10:6,14:8", help="tumor:normal minimum depths; the first is the main one")
    a = p.parse_args()

    thresholds = [tuple(float(v) for v in t.split(":")) for t in a.thresholds.split(",")]
    iv = read_intervals(a.intervals)
    if not iv:
        sys.exit("no chr1-22/X intervals in %s" % a.intervals)
    lab = ["callable_mb_t%gn%g" % t for t in thresholds]
    cols = ["pair", "patient", "tumor", "normal", "calling_mb", "callable_mb"] + lab + \
           ["callable_frac", "tumor_mean_depth", "normal_mean_depth", "thresholds"]
    rows = []
    with open(a.pairs) as f:
        pairs = list(csv.DictReader(f, delimiter="\t"))
    for r in pairs:
        tf, nf = regions_file(a.mosdepth_dir, r["tumor"]), regions_file(a.mosdepth_dir, r["normal"])
        if not tf or not nf:
            print("%s: mosdepth regions file missing (%s)" % (r["pair"], r["tumor"] if not tf else r["normal"]), flush=True)
            continue
        calling, cb, ts, ns = one_pair(tf, nf, iv, thresholds)
        mb = [x / 1e6 for x in cb]
        row = dict(pair=r["pair"], patient=r["patient"], tumor=r["tumor"], normal=r["normal"],
                   calling_mb="%.2f" % (calling / 1e6), callable_mb="%.2f" % mb[0],
                   callable_frac="%.4f" % (cb[0] / calling if calling else 0),
                   tumor_mean_depth="%.2f" % (ts / calling if calling else 0),
                   normal_mean_depth="%.2f" % (ns / calling if calling else 0),
                   thresholds="T>=%g,N>=%g" % thresholds[0])
        for l, v in zip(lab, mb):
            row[l] = "%.2f" % v
        rows.append(row)
        print("%s: calling %.0f Mb, callable %.0f Mb (%.1f%%), depth T %.1f / N %.1f"
              % (r["pair"], calling / 1e6, mb[0], 100 * cb[0] / max(calling, 1), ts / max(calling, 1),
                 ns / max(calling, 1)), flush=True)
    with open(a.out, "w") as o:
        w = csv.DictWriter(o, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("wrote %s (%d of %d pairs)" % (a.out, len(rows), len(pairs)))


if __name__ == "__main__":
    main()
