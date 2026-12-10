#!/bin/bash
# CHORD HRD prediction for a sarek batch on Alpine. Runs the same chord_hrd.R as the local test, inside the R
# container set up by Alpine_setup_postSarek/Alpine_setup_postSarek.sh (run that once first). Reads the figure-inputs bundle made by
# wgs_figures/figure_inputs.sbatch, so run that first. About 1 minute for 30 tumors.
#
#   sbatch chord_hrd.sbatch                                                  # needs BATCH (export BATCH=<sarek outdir> first)
#   sbatch --export=ALL,BATCH=/scratch/alpine/$USER/HNSCC_analysis/1_WGS/<batch> chord_hrd.sbatch
#   ... ,MIN_INDEL=100,MIN_SV=30,BOOTSTRAP=TRUE                              # the defaults (see chord_hrd.R)
# Pass variables with --export=ALL,VAR=value.
#
# Can be submitted from anywhere (it finds its own folder). Software settings come from
# ../Alpine_setup_postSarek/hnscc_env.sh (override with HNSCC_ENV=).
# Output ($OUT, default <batch>/chord): chord_predictions.tsv, chord_contexts.tsv, chord_sv_classes.tsv,
# scripts/ (copy of the R script used), and /scratch/alpine/$USER/transfer/<batch>_chord.tgz for download.
#SBATCH --job-name=chord_hrd
#SBATCH --partition=acpu
#SBATCH --account=amc-general
#SBATCH --qos=cpu-normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=chord_hrd_%j.log
set -euo pipefail

BATCH=${BATCH:?set BATCH= to the sarek output folder of the batch, e.g. /scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2}
NAME=$(basename "$BATCH")
IN=${IN:-$BATCH/figure_inputs}
OUT=${OUT:-$BATCH/chord}
TRANSFER=${TRANSFER:-/scratch/alpine/$USER/transfer}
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

[ -f "$SRC/chord_hrd.R" ] || { echo "ERROR: $SRC/chord_hrd.R not found. (script folder detected as $SRC; set SRC= to override)."; exit 1; }
[ -f "$HNSCC_ENV" ] || { echo "ERROR: $HNSCC_ENV not found (set HNSCC_ENV=)."; exit 1; }
# shellcheck source=../Alpine_setup_postSarek/hnscc_env.sh
source "$HNSCC_ENV"
HNSCC_BINDS+=(-B "$SRC")
hnscc_require_setup r_env
[ -s "$IN/pairs.tsv" ] || { echo "ERROR: no figure-inputs bundle at $IN (run figure_inputs.sbatch first)."; exit 1; }

echo "batch: $BATCH"; echo "input: $IN"; echo "output: $OUT"
mkdir -p "$OUT/scripts" "$TRANSFER"
cp "$SRC/chord_hrd.R" "$OUT/scripts/"

hnscc_R "$SRC/chord_hrd.R" inputs="$IN" out="$OUT" \
  bootstrap="${BOOTSTRAP:-TRUE}" min_indel="${MIN_INDEL:-100}" min_sv="${MIN_SV:-30}"

tar czf "$TRANSFER/${NAME}_chord.tgz" -C "$(dirname "$OUT")" "$(basename "$OUT")"
echo "download: $TRANSFER/${NAME}_chord.tgz"
