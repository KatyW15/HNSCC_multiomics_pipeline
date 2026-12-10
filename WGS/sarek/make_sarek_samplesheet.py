#!/usr/bin/env python3
"""Build the nf-core/sarek samplesheet for one WGS batch from the HNSCC master samplesheet.

    python3 make_sarek_samplesheet.py --master master_samplesheet.csv --batch batch2 \\
        --out batch2_sarek.csv --check-files

Master sheet columns used: patient_id, batch_id, tissue (tumor/normal), sex (XX/XY), modality (only "wgs"
rows are used), sample_id, fastq_1, fastq_2. Output columns: patient,sex,status,sample,lane,fastq_1,fastq_2
(status 1 = tumor, 0 = normal), the format run_sarek.sh checks.

tissue is taken from the master sheet as it is. Fill it from the sequencing core's own sample names, not from a
Tumor/Normal column someone typed: for batch 1 that column was reversed for every WGS library (see README).
This script never changes labels; it only stops on anything inconsistent.
"""

import argparse
import csv
import os
import re
import sys

REQUIRED = ["patient_id", "batch_id", "tissue", "sex", "modality", "sample_id", "fastq_1", "fastq_2"]
STATUS = {"normal": "0", "tumor": "1"}
COLUMNS = ["patient", "sex", "status", "sample", "lane", "fastq_1", "fastq_2"]


def lane_from_fastq(path):
    """Illumina lane (e.g. 'L002') from a FASTQ name; L001 if none."""
    match = re.search(r"_(L\d{3})_", os.path.basename(path))
    return match.group(1) if match else "L001"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--master", required=True, help="master samplesheet CSV")
    parser.add_argument("--out", required=True, help="sarek samplesheet to write")
    parser.add_argument("--batch", nargs="+", help="only these batch_id values")
    parser.add_argument("--patients", nargs="+", help="only these patient_id values (e.g. a one-pair test)")
    parser.add_argument("--check-files", action="store_true", help="stop if a FASTQ does not exist (run on Alpine)")
    args = parser.parse_args()

    with open(args.master, newline="") as handle:
        rows = list(csv.DictReader(handle))
    missing = [c for c in REQUIRED if c not in (rows[0] if rows else {})]
    if missing:
        sys.exit("ERROR: master sheet is missing columns: " + ", ".join(missing))

    errors, out, tissues = [], [], {}
    for row in rows:
        if row["modality"] != "wgs":
            continue
        if args.batch and row["batch_id"] not in args.batch:
            continue
        if args.patients and row["patient_id"] not in args.patients:
            continue
        patient, sample, tissue, sex = row["patient_id"], row["sample_id"], row["tissue"], row["sex"].strip()
        if row["fastq_1"].strip() in ("", "NA"):
            print("WARNING: skipping %s: no FASTQ" % sample, file=sys.stderr)
            continue
        if tissue not in STATUS:
            errors.append("%s: tissue must be tumor or normal, got '%s'" % (sample, tissue))
            continue
        if sample != "%s_%s_wgs" % (patient, tissue):
            errors.append("%s: sample_id should be %s_%s_wgs" % (sample, patient, tissue))
        if sex not in ("XX", "XY"):
            errors.append("%s: sex must be XX or XY, got '%s' (ASCAT/Control-FREEC need it)" % (sample, sex))
        if args.check_files:
            for col in ("fastq_1", "fastq_2"):
                if not os.path.exists(row[col]):
                    errors.append("%s: %s not found: %s" % (sample, col, row[col]))
        tissues.setdefault(patient, []).append(tissue)
        out.append({"patient": patient, "sex": sex, "status": STATUS[tissue], "sample": sample,
                    "lane": lane_from_fastq(row["fastq_1"]), "fastq_1": row["fastq_1"], "fastq_2": row["fastq_2"]})

    if not out and not errors:
        errors.append("no WGS rows left after filtering (--batch / --patients)")
    for patient, found in sorted(tissues.items()):
        if sorted(found) != ["normal", "tumor"]:
            errors.append("patient %s: WGS rows %s; expected one tumor and one normal" % (patient, sorted(found)))
    if errors:
        for message in errors:
            print("ERROR: " + message, file=sys.stderr)
        sys.exit("%d error(s); no samplesheet written" % len(errors))

    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(out)
    print("%s: %d samples, %d pairs" % (args.out, len(out), len(tissues)))


if __name__ == "__main__":
    main()
