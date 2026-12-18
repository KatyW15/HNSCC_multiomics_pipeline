#!/bin/bash
# Coverage QC for a sarek tumor/normal WGS run: genome-wide coverage, GC bias, and how well each driver gene can be
# assessed in each tumor (coding-sequence depth, callable fraction, detection power). Feeds the "Limitations"
# section of the WGS report (wgs_report/limitations_and_qc.md).
# Only this wrapper knows about sarek; coverage_qc.py works from a plain samplesheet.
#
#   sbatch coverage_qc/coverage_qc.sbatch                                   # needs BATCH (export BATCH=<sarek outdir> first)
#   sbatch --export=ALL,BATCH=/scratch/alpine/$USER/HNSCC_analysis/1_WGS/<batch> coverage_qc/coverage_qc.sbatch
#   ... ,EXTRA_GENES=QKI,FUS,...       add genes beyond the driver list (e.g. the circRNA biogenesis list)
#   ... ,REF=/path/Homo_sapiens_assembly38.fasta   else the copy sarek staged in the work dir is used
# Target exons come from target_cds_gencode_v46.bed in this folder: canonical CDS (GENCODE v46 basic) of the driver
# genes and the circRNA biogenesis genes, prebuilt locally because Alpine cannot reach ftp.ebi.ac.uk (2026-12-04).
# A gene not in that file needs the GTF instead: GTF=/path/gencode.v46.basic.annotation.gtf.gz (then the GTF is used).
#
# Genes: every gene in ../wgs_figures/hnscc_drivers.tsv plus always_genes.txt (canonical CDS, GENCODE v46
# basic) + extra_regions.bed
# (TERT promoter). Depth: samtools depth -a, MAPQ >= 20, duplicates/secondary/QC-fail excluded.
# Callable base: tumor >= 10x and normal >= 6x (same rule as the TMB denominator, callable_mb.py).
# Detection power: P(>= 3 alt reads) for a mutation at 25% VAF (clonal heterozygous at 50% purity), averaged over
# the gene's coding bases where the normal has >= 6x.
# Works mid-run: uses csv/recalibrated.csv if sarek has written it, else csv/markduplicates*.csv (the
# markduplicates CRAMs). Samples whose CRAM is not on disk yet are left out.
#
# Output in $OUT (default: qc/coverage_qc inside the sarek output folder): coverage_qc_report.html, fig*.svg,
# coverage_qc_metrics.tsv (per sample), coverage_qc_pairs.tsv (per pair), cds_pair_gene.tsv (per pair x gene:
# depth, % callable, detection power), cds_gene_coverage.tsv, cds_exon_coverage.tsv, genome_bins.tsv, gc_bins.tsv;
# and /scratch/alpine/$USER/transfer/<batch>_coverage_qc.tgz for download (tables and figures, no reads).
#SBATCH --job-name=coverage_qc
#SBATCH --partition=acpu
#SBATCH --account=amc-general
#SBATCH --qos=cpu-normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=coverage_qc_%j.log
set -euo pipefail

BATCH=${BATCH:?set BATCH= to the sarek output folder of the batch, e.g. /scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2}
NAME=$(basename "$BATCH")
OUT=${OUT:-$BATCH/qc/coverage_qc}
WORK=${WORK:-/scratch/alpine/$USER/sarek_nextflow/$(basename "$BATCH")/work}   # the batch's Nextflow work dir
TRANSFER=${TRANSFER:-/scratch/alpine/$USER/transfer}
BIN=1000000
MAPQ=20
TUMOR_MIN=10
NORMAL_MIN=6
GTF_URL=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.basic.annotation.gtf.gz
TARGET_BED=${TARGET_BED:-}   # set by default below to $SRC/target_cds_gencode_v46.bed
GTF=${GTF:-}
script_dir() {  # under sbatch the script runs from a spool copy, so ask Slurm for the submitted path
  if [ -n "${SLURM_JOB_ID:-}" ] && command -v scontrol >/dev/null 2>&1; then
    local cmd
    cmd=$(scontrol show job "$SLURM_JOB_ID" 2>/dev/null | sed -n 's/^ *Command=//p' | head -1)
    if [ -n "$cmd" ] && [ -f "$cmd" ]; then dirname "$(readlink -f "$cmd")"; return; fi
    echo "${SLURM_SUBMIT_DIR:-$PWD}"; return
  fi
  cd "$(dirname "${BASH_SOURCE[0]}")" && pwd
}
SRC=${SRC:-$(script_dir)}
DRIVERS=${DRIVERS:-$SRC/../wgs_figures/hnscc_drivers.tsv}
for f in "$SRC/coverage_qc.py" "$SRC/extra_regions.bed" "$DRIVERS"; do
  [ -f "$f" ] || { echo "ERROR: $f not found (script folder detected as $SRC; set SRC= to override)"; exit 1; }
done
QC=(python3 "$SRC/coverage_qc.py")

# genes: the driver list (first column) + always_genes.txt + EXTRA_GENES
GENES=$(awk -F'\t' 'NR > 1 && $1 != "" { print $1 }' "$DRIVERS" | paste -sd, -)
if [ -f "$SRC/always_genes.txt" ]; then
  GENES=$GENES,$(grep -v '^#' "$SRC/always_genes.txt" | awk 'NF' | paste -sd, -)
fi
[ -n "${EXTRA_GENES:-}" ] && GENES=$GENES,$EXTRA_GENES

# sample sheet: sarek's latest CRAM stage
SHEET=${SHEET:-}
if [ -z "$SHEET" ]; then
  for f in "$BATCH/csv/recalibrated.csv" "$BATCH/csv/markduplicates.csv" "$BATCH/csv/markduplicates_no_table.csv"; do
    [ -s "$f" ] && { SHEET=$f; break; }
  done
fi
[ -n "$SHEET" ] && [ -s "$SHEET" ] || { echo "ERROR: no csv/recalibrated.csv or csv/markduplicates*.csv in $BATCH (set SHEET=)"; exit 1; }

mkdir -p "$OUT/ref" "$OUT/scripts" "$TRANSFER"
cp "$SRC/coverage_qc.sbatch" "$SRC/coverage_qc.py" "$SRC/extra_regions.bed" "$OUT/scripts/"
[ -f "$SRC/target_cds_gencode_v46.bed" ] && cp "$SRC/target_cds_gencode_v46.bed" "$OUT/scripts/"
cd "$OUT"
echo "batch: $BATCH"; echo "output: $OUT"; echo "sample sheet: $SHEET"
echo "genes ($(echo "$GENES" | tr ',' '\n' | wc -l)): $GENES"
python3 --version

# --- samplesheet for coverage_qc.py: patient,sample,status,cram,regions (columns found by header name) ---
echo "patient,sample,status,cram,regions" > samplesheet.csv
awk -F, 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
         { print $c["patient"] "\t" $c["sample"] "\t" $c["status"] "\t" $c["cram"] }' "$SHEET" |
while IFS=$'\t' read -r patient sample status cram; do
  if [ ! -s "$cram" ]; then echo "  $sample: CRAM not on disk yet, left out" >&2; continue; fi
  regions=
  for stage in recal md; do
    f=$BATCH/reports/mosdepth/$sample/$sample.$stage.regions.bed.gz
    [ -s "$f" ] && { regions=$f; break; }
  done
  echo "$patient,$sample,$status,$cram,$regions"
done >> samplesheet.csv
echo "$(($(wc -l < samplesheet.csv) - 1)) samples"

# --- reference: FASTA + .fai (CRAMs decode only against the exact reference they were written with) ---
if [ -z "${REF:-}" ] && [ -s "$BATCH/qc/ref/Homo_sapiens_assembly38.fasta.fai" ]; then
  REF=$BATCH/qc/ref/Homo_sapiens_assembly38.fasta
fi
if [ -z "${REF:-}" ]; then
  FAI=$(find "$WORK" -mindepth 3 -maxdepth 3 -name Homo_sapiens_assembly38.fasta.fai -print -quit)
  FA=${FAI%.fai}
  [ -n "$FAI" ] && [ -e "$FA" ] || { echo "no staged Homo_sapiens_assembly38.fasta(+.fai) in $WORK; rerun with REF=/path/to/it"; exit 1; }
  ln -sf "$(readlink -f "$FA")" ref/Homo_sapiens_assembly38.fasta
  ln -sf "$(readlink -f "$FAI")" ref/Homo_sapiens_assembly38.fasta.fai
  REF=$OUT/ref/Homo_sapiens_assembly38.fasta
fi
[ -s "$REF" ] && [ -s "$REF.fai" ] || { echo "reference or its .fai missing: $REF"; exit 1; }
echo "reference: $(readlink -f "$REF")"

# --- samtools: Alpine module if available, else a container ---
set +u; module load samtools 2>/dev/null || true; set -u
if command -v samtools > /dev/null; then
  ST=(samtools)
else
  IMG=/scratch/alpine/$USER/singularity/samtools_1.21.sif
  mkdir -p "$(dirname "$IMG")"
  [ -s "$IMG" ] || singularity pull "$IMG" https://depot.galaxyproject.org/singularity/samtools:1.21--h50ea8bc_0
  ST=(singularity exec -B "/scratch/alpine/$USER" -B "$(readlink -f "/scratch/alpine/$USER")" "$IMG" samtools)
fi
"${ST[@]}" --version | head -1

# --- 1. driver-gene depth (reads the CRAMs only at the target genes) ---
TARGET_BED=${TARGET_BED:-$SRC/target_cds_gencode_v46.bed}
if [ -n "$GTF" ]; then
  [ -s "$GTF" ] && gzip -t "$GTF" || { echo "ERROR: GTF=$GTF missing or not a valid gzip file ($GTF_URL)"; exit 1; }
  echo "targets: CDS from $GTF"
  "${QC[@]}" cds --outdir . --gtf "$GTF" --genes "$GENES" --extra-bed "$SRC/extra_regions.bed"
else
  [ -s "$TARGET_BED" ] || { echo "ERROR: $TARGET_BED not found (upload it with coverage_qc/, or set GTF=)"; exit 1; }
  echo "targets: $TARGET_BED"
  "${QC[@]}" cds --outdir . --bed "$TARGET_BED" --genes "$GENES" --extra-bed "$SRC/extra_regions.bed"
fi
CRAMS=(); while read -r c; do CRAMS+=("$c"); done < <(tail -n +2 samplesheet.csv | cut -d, -f4)
while read -r region; do
  echo "depth $region" >&2
  "${ST[@]}" depth -a -H -Q "$MAPQ" --reference "$REF" -r "$region" "${CRAMS[@]}"
done < gene_spans.txt | "${QC[@]}" depth --outdir . --samplesheet samplesheet.csv

# --- 2. genome-wide bins from the mosdepth windows; 3. GC per bin ---
"${QC[@]}" bins --outdir . --samplesheet samplesheet.csv --binsize "$BIN"
[ -s gc_bins.tsv ] || "${QC[@]}" gc --outdir . --fasta "$REF" --binsize "$BIN"

# --- 4. report ---
"${QC[@]}" report --outdir . --samplesheet samplesheet.csv --binsize "$BIN" --mapq "$MAPQ" \
  --red "$TUMOR_MIN" --normal-min "$NORMAL_MIN" --power-vaf 0.25 --power-alt 3

tar czf "$TRANSFER/${NAME}_coverage_qc.tgz" -C "$OUT" coverage_qc_report.html $(cd "$OUT" && ls fig*.svg 2>/dev/null) \
  $(cd "$OUT" && ls coverage_qc_*.tsv cds_*.tsv 2>/dev/null) cds_regions.bed samplesheet.csv \
  $(cd "$OUT" && ls genome_bins.tsv genome_depth_hist.tsv gc_bins.tsv 2>/dev/null) scripts
echo "download: $TRANSFER/${NAME}_coverage_qc.tgz"
