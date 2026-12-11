#!/bin/bash
# Collects the small tables the WGS figures need from a sarek batch into one bundle you download and plot
# locally with wgs_figures.R. bcftools only: about 1-2 minutes per pair. Run consensus_calls.sbatch first.
#
#   sbatch figure_inputs.sbatch                                         # needs BATCH (export BATCH=<sarek outdir> first)
#   PAIRS=<patient>_tumor_wgs_vs_<patient>_normal_wgs sbatch figure_inputs.sbatch      # quick test on one pair
#
# Bundle layout (in $OUT, default figure_inputs/ inside the sarek folder, then tarred to
# /scratch/alpine/$USER/transfer/<batch>_figure_inputs.tgz):
#   pairs.tsv                       pair, patient, tumor sample, normal sample
#   csq_format.txt                  VEP CSQ field names (from the consensus VCF header)
#   snv/<pair>.tsv                  consensus calls: chrom pos ref alt CSQ tumor AD normal AD (Mutect2 records)
#   sv/<pair>.tsv                   Manta somatic SVs, PASS only: chrom pos id alt svtype end mateid svlen
#                                   somaticscore, then per sample name=PR=SR (ref,alt read counts)
#   ascat/<pair>.segments.txt, ascat/<pair>.purityploidy.txt
#   cnvkit/<pair>.cns               CNVkit segments (log2 tumor vs normal)
#   consensus_summary.tsv           the consensus run's per-pair summary
#   callable_mb.tsv                 callable genome per pair (TMB denominator; callable_mb.py, from the mosdepth
#                                   windows: calling intervals where tumor >= 10x and normal >= 6x)
# Optional overrides: OUT= WORK= PAIRS= BCFTOOLS= TRANSFER= INTERVALS= (calling-intervals BED; default: downloaded
# from iGenomes, the file sarek used for --genome GATK.GRCh38)
#SBATCH --job-name=fig_inputs
#SBATCH --partition=acpu
#SBATCH --account=amc-general
#SBATCH --qos=cpu-normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=03:00:00
#SBATCH --output=figure_inputs_%j.log
set -euo pipefail

BATCH=${BATCH:?set BATCH= to the sarek output folder of the batch, e.g. /scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2}
NAME=$(basename "$BATCH")
OUT=${OUT:-$BATCH/figure_inputs}
WORK=${WORK:-/scratch/alpine/$USER/sarek_nextflow/$(basename "$BATCH")/work}   # the batch's Nextflow work dir
TRANSFER=${TRANSFER:-/scratch/alpine/$USER/transfer}
INTERVALS_URL=https://ngi-igenomes.s3.amazonaws.com/igenomes/Homo_sapiens/GATK/GRCh38/Annotation/intervals/wgs_calling_regions_noseconds.hg38.bed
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

sarek_container() {  # image sarek used for a process, found via the execution trace and the task's .command.run
  local hash task
  hash=$(grep -h "$1" "$BATCH"/pipeline_info/execution_trace_*.txt | grep -w COMPLETED \
         | grep -oE '\b[0-9a-f]{2}/[0-9a-f]{6}\b' | tail -1 || true)
  if [ -n "$hash" ]; then
    task=$(ls -d "$WORK/$hash"* 2>/dev/null | head -1 || true)
    if [ -n "$task" ]; then grep -oE "[^ '\"]+\.(img|sif)" "$task/.command.run" | head -1 || true; fi
  fi
}
if [ -n "${BCFTOOLS:-}" ]; then
  bt() { "$BCFTOOLS" "$@"; }
else
  BINDS=(-B "/scratch/alpine/$USER" -B "$(readlink -f "/scratch/alpine/$USER")")
  BCF_IMG=$(sarek_container BCFTOOLS_STATS)
  [ -n "$BCF_IMG" ] || { echo "bcftools container not found via $BATCH/pipeline_info"; exit 1; }
  bt() { singularity exec "${BINDS[@]}" "$BCF_IMG" bcftools "$@"; }
fi
bt --version | head -1

mkdir -p "$OUT"/{snv,sv,ascat,cnvkit,scripts} "$TRANSFER"
cp "$SRC/figure_inputs.sbatch" "$SRC/callable_mb.py" "$OUT/scripts/" 2>/dev/null || true
echo "batch: $BATCH"; echo "output: $OUT"

if [ -n "${PAIRS:-}" ]; then
  tr ',' '\n' <<< "$PAIRS" > "$OUT/pairs.list"
else
  ls -d "$BATCH"/variant_calling/mutect2/*_vs_* | xargs -n1 basename > "$OUT/pairs.list"
fi

printf 'pair\tpatient\ttumor\tnormal\n' > "$OUT/pairs.tsv"
missing=0
while read -r P; do
  T=${P%%_vs_*}; N=${P#*_vs_}; PT=${T%%_*}
  printf '%s\t%s\t%s\t%s\n' "$P" "$PT" "$T" "$N" >> "$OUT/pairs.tsv"

  # SNVs/indels: consensus VCF (Mutect2 records). Samples tagged by name, the R script picks tumor/normal.
  VCF=$BATCH/consensus/$P/$P.consensus.vcf.gz
  if [ -s "$VCF" ]; then
    [ -s "$OUT/csq_format.txt" ] || bt view -h "$VCF" > "$OUT/consensus.hdr"
    [ -s "$OUT/csq_format.txt" ] || { grep -m1 '^##INFO=<ID=CSQ' "$OUT/consensus.hdr" \
        | sed 's/.*Format: //; s/">$//' | tr '|' '\n' > "$OUT/csq_format.txt"; rm -f "$OUT/consensus.hdr"; }
    bt query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/CSQ[\t%SAMPLE=%AD]\n' "$VCF" > "$OUT/snv/$P.tsv"
  else
    echo "$P: no consensus VCF ($VCF)"; missing=$((missing + 1))
  fi

  # Manta somatic SVs, PASS only
  SV=$BATCH/variant_calling/manta/$P/$P.manta.somatic_sv.vcf.gz
  if [ -s "$SV" ]; then
    bt query -i 'FILTER="PASS"' \
      -f '%CHROM\t%POS\t%ID\t%ALT\t%INFO/SVTYPE\t%INFO/END\t%INFO/MATEID\t%INFO/SVLEN\t%INFO/SOMATICSCORE[\t%SAMPLE=%PR=%SR]\n' \
      "$SV" > "$OUT/sv/$P.tsv"
  else
    echo "$P: no Manta somatic VCF"; missing=$((missing + 1))
  fi

  # copy number
  for f in segments purityploidy; do
    src=$BATCH/variant_calling/ascat/$P/$P.$f.txt
    if [ -s "$src" ]; then cp "$src" "$OUT/ascat/"; else echo "$P: no ASCAT $f"; fi
  done
  cns=$BATCH/variant_calling/cnvkit/$P/$T.cns
  if [ -s "$cns" ]; then cp "$cns" "$OUT/cnvkit/$P.cns"; else echo "$P: no CNVkit $cns"; fi
  echo "$P: $( [ -s "$OUT/snv/$P.tsv" ] && wc -l < "$OUT/snv/$P.tsv" || echo 0) SNV/indels, $( [ -s "$OUT/sv/$P.tsv" ] && wc -l < "$OUT/sv/$P.tsv" || echo 0) SVs"
done < "$OUT/pairs.list"

cp "$BATCH/consensus/${NAME}_consensus_summary.tsv" "$OUT/consensus_summary.tsv" 2>/dev/null \
  || echo "no consensus summary found"

# callable genome per pair (TMB denominator); without it wgs_figures.R falls back to a fixed 2,900 Mb
echo; echo "callable Mb (mosdepth windows in $BATCH/reports/mosdepth)"
if [ -z "${INTERVALS:-}" ]; then
  INTERVALS=$OUT/calling_regions.hg38.bed
  [ -s "$INTERVALS" ] || curl -fsSL -o "$INTERVALS" "$INTERVALS_URL" || { echo "could not download $INTERVALS_URL"; rm -f "$INTERVALS"; }
fi
if [ -s "${INTERVALS:-}" ] && [ -f "$SRC/callable_mb.py" ]; then
  python3 "$SRC/callable_mb.py" --pairs "$OUT/pairs.tsv" --mosdepth-dir "$BATCH/reports/mosdepth" \
    --intervals "$INTERVALS" --out "$OUT/callable_mb.tsv" || { echo "callable_mb.py failed"; missing=$((missing + 1)); }
else
  echo "callable Mb skipped (no intervals BED or no $SRC/callable_mb.py)"; missing=$((missing + 1))
fi

tar -czf "$TRANSFER/${NAME}_figure_inputs.tgz" -C "$(dirname "$OUT")" "$(basename "$OUT")"
echo
echo "$missing missing inputs (see above)"
echo "bundle: $TRANSFER/${NAME}_figure_inputs.tgz ($(du -h "$TRANSFER/${NAME}_figure_inputs.tgz" | cut -f1))"
