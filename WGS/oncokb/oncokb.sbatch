#!/bin/bash
# OncoKB annotation of a sarek batch on Alpine: which somatic mutations and amplifications/deep deletions are
# oncogenic, and the per-patient driver table for the WGS report. Same three scripts as the local test:
#   oncokb_prep.R   de-identified query files (random S01.. sample IDs; no patient IDs, read counts or VAFs)
#   oncokb_run.py   OncoKB lookups (tumor type HNSC, GRCh38) with MSK's oncokb-annotator
#   oncokb_post.R   answers mapped back to patients; driver events and drivers_per_patient.tsv
# Needs Alpine_setup_postSarek.sh modules r_env and oncokb (run once), the figure-inputs bundle
# (wgs_figures/figure_inputs.sbatch), the OncoKB token in ~/.oncokb_token (chmod 600), and internet access.
# A few minutes for 30 tumors.
#
#   sbatch oncokb.sbatch                                                         # batch1_final (default)
#   sbatch --export=ALL,BATCH=/scratch/alpine/$USER/HNSCC_analysis/1_WGS/<batch> oncokb.sbatch
#   CLINICAL=/path/master_samplesheet.csv         patient_id + sex (CNVkit male chrX correction). REQUIRED;
#                                                 run_downstream.sh passes it, a standalone sbatch must too
#   ... ,CN=auto                                   ASCAT where plausible, else CNVkit (default cnvkit, as wgs_figures.R)
#   ... ,COVERAGE=<coverage_qc folder>             default <batch>/qc/coverage_qc if it exists: driver genes the
#                                                  tumor's coverage cannot assess are "low coverage", not wild type
#   ... ,LOWSUPPORT=<tp53_check folder>            default <batch>/tp53_check if it has a *_low_support.tsv
#   (COVERAGE=none / LOWSUPPORT=none to leave either out)
#
# Can be submitted from anywhere (it finds its own folder). It also needs ../wgs_figures/ (shared readers) and
# ../Alpine_setup_postSarek/ next to this folder.
# Output ($OUT, default <batch>/oncokb): drivers_per_patient.tsv, driver_events.tsv, oncokb_mutations.tsv,
# oncokb_cna.tsv, oncokb_version.tsv, query/ (exactly what was sent), annotated/ (OncoKB's answers),
# private/ (patient key), scripts/; and /scratch/alpine/$USER/transfer/<batch>_oncokb.tgz for download
# (everything except private/, which never leaves Alpine).
#SBATCH --job-name=oncokb
#SBATCH --partition=acpu
#SBATCH --account=amc-general
#SBATCH --qos=cpu-normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=oncokb_%j.log
set -euo pipefail

BATCH=${BATCH:-/scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch1_final}
NAME=$(basename "$BATCH")
IN=${IN:-$BATCH/figure_inputs}
OUT=${OUT:-$BATCH/oncokb}
TRANSFER=${TRANSFER:-/scratch/alpine/$USER/transfer}
CN=${CN:-cnvkit}
COVERAGE=${COVERAGE:-$BATCH/qc/coverage_qc}
LOWSUPPORT=${LOWSUPPORT:-$BATCH/tp53_check}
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
CLINICAL=${CLINICAL:?set CLINICAL= to the master samplesheet CSV with patient_id and sex, e.g. --export=ALL,CLINICAL=/projects/$USER/HNSCC_analysis/samplesheets/master_samplesheet.csv}

for f in oncokb_prep.R oncokb_run.py oncokb_post.R ../wgs_figures/wgs_common.R ../wgs_figures/hnscc_drivers.tsv; do
  [ -f "$SRC/$f" ] || { echo "ERROR: $SRC/$f not found (script folder detected as $SRC; set SRC= to override)."; exit 1; }
done
[ -f "$HNSCC_ENV" ] || { echo "ERROR: $HNSCC_ENV not found (set HNSCC_ENV=)."; exit 1; }
[ -f "$CLINICAL" ] || { echo "ERROR: clinical file $CLINICAL not found; pass CLINICAL= (needs patient_id and sex)."; exit 1; }
# shellcheck source=../Alpine_setup_postSarek/hnscc_env.sh
source "$HNSCC_ENV"
SRC_PARENT=$(cd "$SRC/.." && pwd)
HNSCC_BINDS+=(-B "$SRC_PARENT" -B "$(cd "$(dirname "$CLINICAL")" && pwd)")
hnscc_require_setup r_env oncokb
[ -s "$IN/pairs.tsv" ] || { echo "ERROR: no figure-inputs bundle at $IN (run figure_inputs.sbatch first)."; exit 1; }
[ -f "$ONCOKB_TOKEN_FILE" ] || { echo "ERROR: OncoKB token file $ONCOKB_TOKEN_FILE not found."; exit 1; }

echo "batch: $BATCH"; echo "input: $IN"; echo "output: $OUT"; echo "clinical: $CLINICAL"
rm -rf "$OUT/query" "$OUT/annotated" "$OUT/private"   # never mix answers from an earlier run with new random IDs
mkdir -p "$OUT/scripts" "$OUT/annotated" "$TRANSFER"
cp "$SRC/oncokb_prep.R" "$SRC/oncokb_run.py" "$SRC/oncokb_post.R" "$SRC/../wgs_figures/wgs_common.R" "$OUT/scripts/"
RUN=(hnscc_py "$SRC/oncokb_run.py" --annotator "$ONCOKB_ANNOTATOR" --token-file "$ONCOKB_TOKEN_FILE")

echo; echo "== OncoKB gene list"
"${RUN[@]}" genes "$OUT/annotated/cancerGeneList.txt"
echo; echo "== 1/3 query files"
hnscc_R "$SRC/oncokb_prep.R" inputs="$IN" out="$OUT" gene_list="$OUT/annotated/cancerGeneList.txt" \
  clinical="$CLINICAL" cn="$CN"
echo; echo "== 2/3 OncoKB lookups"
"${RUN[@]}" maf "$OUT/query/mutations.maf" "$OUT/annotated/mutations.oncokb.maf"
"${RUN[@]}" cna "$OUT/query/cna.tsv" "$OUT/annotated/cna.oncokb.tsv"
echo; echo "== 3/3 driver calls"
POST=(dir="$OUT")
if [ "$COVERAGE" != none ] && [ -s "$COVERAGE/cds_pair_gene.tsv" ]; then POST+=(coverage="$COVERAGE"); echo "coverage: $COVERAGE"
else echo "coverage: not used (no $COVERAGE/cds_pair_gene.tsv)"; fi
if [ "$LOWSUPPORT" != none ] && ls "$LOWSUPPORT"/*_low_support.tsv >/dev/null 2>&1; then POST+=(lowsupport="$LOWSUPPORT"); echo "low support: $LOWSUPPORT"
else echo "low support: not used (no $LOWSUPPORT/*_low_support.tsv)"; fi
hnscc_R "$SRC/oncokb_post.R" "${POST[@]}"

# the bundle leaves out private/ (the ID <-> pseudonym key): it stays on Alpine only
tar czf "$TRANSFER/${NAME}_oncokb.tgz" --exclude="$(basename "$OUT")/private" -C "$(dirname "$OUT")" "$(basename "$OUT")"
echo "download: $TRANSFER/${NAME}_oncokb.tgz"
