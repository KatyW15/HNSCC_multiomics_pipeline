#!/bin/bash
# MSIsensor-pro on every tumor/normal pair of a sarek batch, outside Nextflow.
#
# Why: in batch1_final_muse (2026-12-10) sarek created only ONE MSISENSORPRO_MSISOMATIC task (the first pair) for 30 pairs:
# the user-supplied --msisensorpro_scan list is consumed once, so a resume cannot fill in the other 29. This runs the
# same tool (msisensor-pro 1.3.0, the image sarek uses) with the same GRCh38 scan list on the recalibrated CRAMs.
#
#   sbatch msisensorpro_pairs.sbatch                      # submits the array + summary; needs BATCH (export BATCH=<sarek outdir> first)
#   sbatch --export=ALL,PAIRS=<patient> msisensorpro_pairs.sbatch   # subset (patients, ':'-separated)
#   STEP=summary bash msisensorpro_pairs.sbatch           # only rebuild the summary table
#
# Needs setup module msisensorpro (Alpine_setup_postSarek.sh): image, GATK.GRCh38 FASTA and scan list.
# Output ($OUT, default <batch>/msisensorpro):
#   <pair>/<pair>           MSIsensor-pro report (+ _dis, _all, _unstable)
#   msisensorpro_summary.tsv  pair, total_sites, unstable_sites, msi_score_pct (same format as the MuSE run's table)
#   logs/, scripts/
# Check: that one pair should match sarek's own result in batch1_final/muse_run/msisensorpro_summary.tsv (499046 sites, 0.02%;
# the separate MuSE run, batch1_final_muse, was moved there on 2026-12-11).
#SBATCH --job-name=msisensorpro
#SBATCH --partition=acpu
#SBATCH --account=amc-general
#SBATCH --qos=cpu-normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=msisensorpro_submit_%j.log
set -euo pipefail

BATCH=${BATCH:?set BATCH= to the sarek output folder of the batch, e.g. /scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2}
OUT=${OUT:-$BATCH/msisensorpro}
SAREK_MSI=${SAREK_MSI:-$BATCH/muse_run/msisensorpro_summary.tsv}   # batch 1 only (optional cross-check; skipped if absent)
STEP=${STEP:-submit}
THREADS=${THREADS:-8}
SHEET=$BATCH/csv/recalibrated.csv   # patient,sex,status,sample,cram,crai (status 1 = tumor)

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
HNSCC_ENV=${HNSCC_ENV:-$SRC/../Alpine_setup_postSarek/hnscc_env.sh}
[ -f "$HNSCC_ENV" ] || { echo "ERROR: $HNSCC_ENV not found (set HNSCC_ENV= or SRC=)."; exit 1; }
# shellcheck source=../Alpine_setup_postSarek/hnscc_env.sh
source "$HNSCC_ENV"

summary() {
  local out=$OUT/msisensorpro_summary.tsv n=0 P f
  printf 'pair\ttotal_sites\tunstable_sites\tmsi_score_pct\n' > "$out"
  while IFS=$'\t' read -r P _ _ _ _; do
    f=$OUT/$P/$P
    if [ -s "$f" ]; then
      awk -F'\t' -v OFS='\t' -v p="$P" 'NR == 1 && $1 !~ /^Total/ { print "  unexpected header in " FILENAME > "/dev/stderr"; exit 1 }
                                         NR == 2 { print p, $1, $2, $3; exit }' "$f" >> "$out"
      n=$((n + 1))
    else
      echo "  $P: no report ($f); see $OUT/logs/"
    fi
  done < "$OUT/pairs.tsv"
  echo "MSI table: $out ($n of $(wc -l < "$OUT/pairs.tsv") pairs)"
  column -t "$out"
  if [ -s "$SAREK_MSI" ]; then   # same pair run by sarek: the numbers should agree
    echo; echo "compare with sarek ($SAREK_MSI):"
    awk -F'\t' 'NR == FNR { if (FNR > 1) s[$1] = $2 "\t" $3 "\t" $4; next }
                FNR > 1 && ($1 in s) { split(s[$1], a, "\t"); print "  " $1 ": here " $2 " sites, " $4 "%; sarek " a[1] " sites, " a[3] "%" \
                                       (($2 == a[1] && $4 == a[3]) ? "  (identical)" : "  (DIFFERENT: check settings)") }' "$SAREK_MSI" "$out"
  fi
}

case "$STEP" in
submit)
  hnscc_require_setup msisensorpro
  for f in "$MSI_IMG" "$MSI_SCAN" "$REF_FASTA" "$SHEET"; do [ -s "$f" ] || { echo "ERROR: missing $f"; exit 1; }; done
  if [ ! -s "$REF_FASTA.fai" ]; then   # CRAM decoding needs the index; build it once here, not in 30 tasks at the same time
    echo "indexing $REF_FASTA (one-off, a few minutes)"
    awk 'BEGIN { OFS = "\t" }
         /^>/ { if (name != "") print name, len, off, lb, lb + 1
                pos += length($0) + 1; split(substr($0, 2), w, /[ \t]/); name = w[1]; len = 0; off = pos; lb = 0; next }
         { if (!lb) lb = length($0); len += length($0); pos += length($0) + 1 }
         END { if (name != "") print name, len, off, lb, lb + 1 }' "$REF_FASTA" > "$REF_FASTA.fai.tmp"
    mv "$REF_FASTA.fai.tmp" "$REF_FASTA.fai"
  fi
  echo "reference index: $(wc -l < "$REF_FASTA.fai") contigs"
  mkdir -p "$OUT/logs" "$OUT/scripts"
  if [ "$(readlink -f "$SRC")" != "$(readlink -f "$OUT/scripts")" ]; then cp "$SRC/msisensorpro_pairs.sbatch" "$OUT/scripts/"; fi
  # pairs from sarek's own sheet: one tumor (status 1) and one normal (status 0) per patient; labels are not changed
  awk -F, -v OFS='\t' -v want="${PAIRS:-}" '
    NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
    { p = $c["patient"]; if (want != "" && (":" want ":") !~ (":" p ":")) next
      if ($c["status"] == 1) { t[p] = $c["sample"]; tc[p] = $c["cram"] } else { n[p] = $c["sample"]; nc[p] = $c["cram"] } }
    END { for (p in t) if (p in n) print t[p] "_vs_" n[p], t[p], tc[p], n[p], nc[p]
          for (p in t) if (!(p in n)) print "WARNING: no normal for " p > "/dev/stderr"
          for (p in n) if (!(p in t)) print "WARNING: no tumor for " p > "/dev/stderr" }' "$SHEET" | sort > "$OUT/pairs.tsv"
  N=$(wc -l < "$OUT/pairs.tsv" | tr -d " ")
  [ "$N" -gt 0 ] || { echo "ERROR: no pairs (PAIRS=${PAIRS:-})"; exit 1; }
  while IFS=$'\t' read -r _ _ tc _ nc; do
    for f in "$tc" "$nc"; do [ -s "$f" ] && [ -s "$f.crai" ] || { echo "ERROR: missing CRAM/index $f"; exit 1; }; done
  done < "$OUT/pairs.tsv"
  echo "batch $BATCH: $N pairs -> $OUT"; echo "list $MSI_SCAN"; echo "reference $REF_FASTA"
  EXP="ALL,BATCH=$BATCH,OUT=$OUT,THREADS=$THREADS,SRC=$OUT/scripts,HNSCC_ENV=$HNSCC_ENV"
  A=$(sbatch --parsable --array=1-"$N" --export="$EXP,STEP=pair" --cpus-per-task="$THREADS" --mem=32G --time=23:00:00 \
        -o "$OUT/logs/pair_%A_%a.log" "$OUT/scripts/msisensorpro_pairs.sbatch")
  S=$(sbatch --parsable --dependency=afterany:"$A" --export="$EXP,STEP=summary" -o "$OUT/logs/summary_%j.log" \
        "$OUT/scripts/msisensorpro_pairs.sbatch")
  echo "submitted array $A ($N pairs) and summary $S"
  echo "summary log: $OUT/logs/summary_$S.log"
  ;;
pair)
  i=${SLURM_ARRAY_TASK_ID:?run through the submit step}
  IFS=$'\t' read -r P T TC NM NC < <(sed -n "${i}p" "$OUT/pairs.tsv")
  mkdir -p "$OUT/$P"
  echo "$P: tumor $TC"; echo "$P: normal $NC"; date
  # -g: the CRAMs are decoded against the same GATK.GRCh38 FASTA sarek used (msisensor-pro checks it matches)
  hnscc_msisensorpro msi -d "$MSI_SCAN" -t "$TC" -n "$NC" -g "$REF_FASTA" -o "$OUT/$P/$P" -b "$THREADS"
  date; cat "$OUT/$P/$P"
  ;;
summary)
  summary
  ;;
*) echo "unknown STEP=$STEP (submit|pair|summary)"; exit 1 ;;
esac
