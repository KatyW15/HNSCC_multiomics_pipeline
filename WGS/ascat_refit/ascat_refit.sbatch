#!/bin/bash
# ASCAT refit for a sarek batch: reruns ASCAT's segmentation + fit from the LogR/BAF files sarek published,
# with higher segmentation penalties and a ploidy floor, and suggests one plausible fit per pair.
# No BAM is read and sarek is not rerun. Uses sarek's own ASCAT container and GC/RT correction files.
# Details and plausibility rules: ascat_refit.R.
#
#   sbatch --export=ALL,BATCH=/scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch1_tnfix,WORK=/scratch/alpine/$USER/sarek_nextflow/test/work ascat_refit.sbatch
#   sbatch ascat_refit.sbatch                         # needs BATCH (export BATCH=<sarek outdir> first)
#   ... ,PAIRS=<pair>[:<pair>...]                     # subset, e.g. a quick test on one pair
#   ... ,PENALTIES=70:150:300,MIN_PLOIDY=1.5:1.9      # the defaults
#   BATCH=... WORK=... STEP=save_ref bash ascat_refit.sbatch   # save GC/RT files to /projects first, so the
#                                                    # sarek work dir can be deleted (also done by the first run)
# Pass variables with --export=ALL,VAR=value (a VAR=value prefix before sbatch is not used). Separate list items
# with ':' -- sbatch splits --export at every comma (commas are still accepted when the script is run with bash).
#
# Run from the folder holding ascat_refit.R. The first job lists the pairs and submits one array task per pair
# plus a summary job that waits for all of them.
# Output ($OUT, default <batch>/ascat_refit):
#   ascat_refit_selected.tsv   one row per pair: suggested setting, purity, ploidy, how many settings agree
#   ascat_refit_fits.tsv       every pair x setting with its verdict
#   selected/                  suggested fits in sarek's file layout (wgs_figures.R input)
#   <pair>/<setting>/          segments, metrics, sunrise and copy-number profile PNGs
# and a download bundle in /scratch/alpine/$USER/transfer/<batch>_ascat_refit.tgz
#SBATCH --job-name=ascat_refit
#SBATCH --partition=acpu
#SBATCH --account=amc-general
#SBATCH --qos=cpu-normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=ascat_refit_%A_%a.log
set -euo pipefail

BATCH=${BATCH:?set BATCH= to the sarek output folder of the batch, e.g. /scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2}
NAME=$(basename "$BATCH")
WORK=${WORK:-/scratch/alpine/$USER/sarek_nextflow/$NAME/work}
OUT=${OUT:-$BATCH/ascat_refit}
PENALTIES=${PENALTIES:-70,150,300}; PENALTIES=${PENALTIES//:/,}     # ':' or ',' between items; ',' for the R script
MIN_PLOIDY=${MIN_PLOIDY:-1.5,1.9}; MIN_PLOIDY=${MIN_PLOIDY//:/,}
STEP=${STEP:-submit}
SRC=${SRC:-${SLURM_SUBMIT_DIR:-$PWD}}          # folder with ascat_refit.R (the batch copy of the script is in $OUT)
ASC=$BATCH/variant_calling/ascat
BINDS=(-B "/scratch/alpine/$USER" -B "$(readlink -f "/scratch/alpine/$USER")" -B "$SRC")

sarek_task() {  # work dir of the newest COMPLETED task of a sarek process
  local hash
  hash=$(grep -h "$1" "$BATCH"/pipeline_info/execution_trace_*.txt | grep -w COMPLETED \
         | grep -oE '\b[0-9a-f]{2}/[0-9a-f]{6}\b' | tail -1 || true)
  [ -n "$hash" ] && ls -d "$WORK/$hash"* 2>/dev/null | head -1 || true
}

# container + GC/RT files. Saved in $REF_DIR (on /projects) the first time, so the refit keeps working after
# the sarek work dir is deleted. Otherwise taken from a finished sarek ASCAT task, i.e. exactly what sarek used.
REF_DIR=${REF_DIR:-/projects/$USER/HNSCC_analysis/ref/ascat}
find_ref() {
  if [ -s "$REF_DIR/ref.env" ]; then
    source "$REF_DIR/ref.env"
    [ -s "$IMG" ] && [ -s "$GC" ] && [ -s "$RT" ] || { echo "$REF_DIR/ref.env points to missing files"; exit 1; }
    echo "reference files from $REF_DIR"; return
  fi
  local TASK STAGED
  TASK=$(sarek_task ':ASCAT (')
  [ -n "$TASK" ] || { echo "no COMPLETED sarek ASCAT task found via $BATCH/pipeline_info + $WORK (set WORK=?)"; exit 1; }
  IMG=$(grep -oE "[^ '\"]+\.(img|sif)" "$TASK/.command.run" | head -1 || true)
  [ -s "$IMG" ] || { echo "ASCAT container not found in $TASK/.command.run"; exit 1; }
  # the module reads each correction file from a staged folder: list.files("<folder>") -> one file
  mapfile -t STAGED < <(grep -oE 'list\.files\("[^"]+"' "$TASK/.command.sh" | sed 's/.*("//; s/"$//')
  [ "${#STAGED[@]}" -ge 2 ] || { echo "could not find the GC/RT folders in $TASK/.command.sh"; exit 1; }
  GC=$(readlink -f "$(find -L "$TASK/${STAGED[0]}" -type f | head -1)")
  RT=$(readlink -f "$(find -L "$TASK/${STAGED[1]}" -type f | head -1)")
  [ -s "$GC" ] && [ -s "$RT" ] || { echo "GC/RT correction files not found under $TASK"; exit 1; }
  case "$IMG" in "$WORK"/*) echo "ASCAT container is inside the work dir ($IMG); copy it out first"; exit 1 ;; esac
  mkdir -p "$REF_DIR"
  cp "$GC" "$RT" "$REF_DIR/"
  GC=$REF_DIR/$(basename "$GC"); RT=$REF_DIR/$(basename "$RT")
  printf 'IMG=%q\nGC=%q\nRT=%q\n' "$IMG" "$GC" "$RT" > "$REF_DIR/ref.env"
  echo "saved GC/RT files to $REF_DIR (container stays in the singularity cache: $IMG)"
}
[ -d "$REF_DIR" ] && BINDS+=(-B "$REF_DIR" -B "$(readlink -f "$REF_DIR")")

case "$STEP" in
save_ref)   # STEP=save_ref bash ascat_refit.sbatch : only save the reference files (before deleting the work dir)
  find_ref
  ;;

submit)
  for f in ascat_refit.R ascat_refit.sbatch; do
    [ -s "$SRC/$f" ] || { echo "$f not found in $SRC (run sbatch from its folder, or set SRC=)"; exit 1; }
  done
  [ -d "$ASC" ] || { echo "no sarek ASCAT output: $ASC"; exit 1; }
  mkdir -p "$OUT/scripts" "$OUT/logs"
  # copy by name from $SRC: under sbatch, $0 is Slurm's spooled copy (".../slurm_script"), not this file
  if [ "$(readlink -f "$SRC")" != "$(readlink -f "$OUT/scripts")" ]; then
    cp "$SRC/ascat_refit.R" "$SRC/ascat_refit.sbatch" "$OUT/scripts/"
  fi

  find_ref
  # pairs: every sarek ASCAT folder with LogR/BAF files (or PAIRS=); sex from sarek's ASCAT metrics, else the samplesheet
  SHEET=${SHEET:-$BATCH/samplesheet_used.csv}
  : > "$OUT/pairs.tsv"
  if [ -n "${PAIRS:-}" ]; then list=$(tr ',:' '\n\n' <<< "$PAIRS"); else list=$(ls "$ASC"); fi
  for p in $list; do
    [ -s "$ASC/$p/$p.tumour_tumourLogR.txt" ] || { echo "  skip $p: no LogR file"; continue; }
    sex=""
    if [ -s "$ASC/$p/$p.metrics.txt" ]; then
      sex=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)if($i=="sex")c=i} NR==2&&c{print $c}' "$ASC/$p/$p.metrics.txt")
    fi
    if [ -z "$sex" ] && [ -s "$SHEET" ]; then
      sex=$(awk -F, -v pt="${p%%_*}" '$1==pt{print $2; exit}' "$SHEET")
    fi
    [[ "$sex" == XX || "$sex" == XY ]] || { echo "  skip $p: sex unknown (metrics and $SHEET)"; continue; }
    printf '%s\t%s\n' "$p" "$sex" >> "$OUT/pairs.tsv"
  done
  N=$(wc -l < "$OUT/pairs.tsv")
  [ "$N" -gt 0 ] || { echo "no pairs to fit"; exit 1; }
  printf 'IMG=%q\nGC=%q\nRT=%q\n' "$IMG" "$GC" "$RT" > "$OUT/inputs.env"
  echo "batch $BATCH: $N pairs; penalties $PENALTIES; min ploidy $MIN_PLOIDY"
  echo "container $IMG"; echo "GC $GC"; echo "RT $RT"

  # lists go through --export with ':' (sbatch splits --export at commas); the job turns them back into commas
  EXP="ALL,BATCH=$BATCH,WORK=$WORK,OUT=$OUT,PENALTIES=${PENALTIES//,/:},MIN_PLOIDY=${MIN_PLOIDY//,/:},SRC=$OUT/scripts"
  A=$(sbatch --parsable --array=1-"$N" --export="$EXP,STEP=fit" -o "$OUT/logs/fit_%A_%a.log" "$OUT/scripts/ascat_refit.sbatch")
  S=$(sbatch --parsable --dependency=afterany:"$A" --export="$EXP,STEP=summary" --cpus-per-task=1 --mem=4G --time=00:30:00 \
        -o "$OUT/logs/summary_%j.log" "$OUT/scripts/ascat_refit.sbatch")
  echo "submitted fits $A (array 1-$N) and summary $S; logs in $OUT/logs"
  ;;

fit)
  source "$OUT/inputs.env"
  read -r PAIR SEX < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$OUT/pairs.tsv")
  echo "$PAIR ($SEX)"
  singularity exec "${BINDS[@]}" "$IMG" Rscript "$SRC/ascat_refit.R" mode=fit pair="$PAIR" indir="$ASC/$PAIR" \
    out="$OUT" gc="$GC" rt="$RT" sex="$SEX" penalties="$PENALTIES" min_ploidy="$MIN_PLOIDY"
  ;;

summary)
  source "$OUT/inputs.env"
  singularity exec "${BINDS[@]}" "$IMG" Rscript "$SRC/ascat_refit.R" mode=summary out="$OUT"
  T=/scratch/alpine/$USER/transfer; mkdir -p "$T"
  ( cd "$OUT" && tar czf "$T/${NAME}_ascat_refit.tgz" ascat_refit_*.tsv pairs.tsv selected \
      $(find . -mindepth 2 \( -name '*.png' -o -name fits.tsv \) | sed 's|^\./||') )
  echo "bundle: $T/${NAME}_ascat_refit.tgz ($(du -h "$T/${NAME}_ascat_refit.tgz" | cut -f1))"
  ;;
*) echo "STEP must be submit, fit, summary or save_ref"; exit 1 ;;
esac
