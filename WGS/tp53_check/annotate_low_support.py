#!/usr/bin/env python3
"""Fill in the consequence / protein change of low-support calls, using Ensembl's VEP REST API.

    python3 -I annotate_low_support.py <batch>_tp53_low_support.tsv [-o OUT.tsv] [--transcript ENST...]

tp53_check finds low-support mutations in the reads, so a call that no variant caller emitted has no VEP
annotation and its `consequence` / `protein` columns are empty. The oncoprint colours a low-support cell by its
mutation class, so those rows would be drawn as "Unclassified". This fills them from the position and alleles.

Only coordinates and alleles are sent (chrom, pos, ref, alt) - never a sample or patient ID.

Run it locally: Alpine's compute nodes cannot reach EBI (rest.ensembl.org), checked 2026-12-08. Output defaults
to annotated/<same file name>, so wgs_figures.R can be pointed at that folder with lowsupport=<...>/annotated.
Rows that already carry a consequence are left untouched.
"""
import argparse
import csv
import json
import os
import sys
import urllib.request

REST = "https://rest.ensembl.org/vep/human/region"
TP53_MANE = "ENST00000269305"   # TP53 MANE Select; -t for another gene's transcript


def vep(variants, transcript):
    """variants: list of (chrom, pos, ref, alt) -> {key: (consequence, hgvsp)}"""
    body = {"variants": [f"{c.replace('chr','')} {p} . {r} {a} . . ." for c, p, r, a in variants], "hgvs": 1}
    req = urllib.request.Request(REST, data=json.dumps(body).encode(),
                                 headers={"Content-Type": "application/json", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as fh:
        res = json.load(fh)
    out = {}
    for v in res:
        f = v["input"].split()
        key = ("chr" + f[0], f[1], f[3], f[4])
        tc = [t for t in v.get("transcript_consequences", []) if t.get("transcript_id") == transcript]
        if not tc:   # fall back to the most severe consequence Ensembl reports for the variant
            out[key] = (v.get("most_severe_consequence", ""), "")
            continue
        t = tc[0]
        out[key] = (",".join(t.get("consequence_terms", [])), t.get("hgvsp", "").split(":")[-1])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tsv")
    ap.add_argument("-o", "--out")
    ap.add_argument("-t", "--transcript", default=TP53_MANE)
    opt = ap.parse_args()

    with open(opt.tsv, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        sys.exit("no rows in " + opt.tsv)
    for c in ("chrom", "pos", "ref", "alt"):
        if c not in rows[0]:
            sys.exit(f"{opt.tsv}: no '{c}' column")

    todo = sorted({(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in rows
                   if not r.get("consequence", "").strip('"')})
    print(f"{len(rows)} rows, {len(todo)} distinct variants to annotate", file=sys.stderr)
    ann = vep(todo, opt.transcript) if todo else {}
    for k, v in sorted(ann.items()):
        print(f"  {k[0]}:{k[1]} {k[2]}>{k[3]} -> {v[0]} {v[1]}", file=sys.stderr)

    n = 0
    for r in rows:
        if r.get("consequence", "").strip('"'):
            continue
        hit = ann.get((r["chrom"], r["pos"], r["ref"], r["alt"]))
        if hit:
            r["consequence"], n = hit[0], n + 1
            if not r.get("protein", "").strip('"'):
                r["protein"] = hit[1]

    out = opt.out or os.path.join(os.path.dirname(os.path.abspath(opt.tsv)), "annotated",
                                  os.path.basename(opt.tsv))
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"annotated {n} rows -> {out}", file=sys.stderr)


if __name__ == "__main__":
    main()
