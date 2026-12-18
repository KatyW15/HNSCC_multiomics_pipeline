#!/bin/bash
# Submits every downstream WGS module for one finished sarek batch, in the right order (Slurm dependencies), with
# one command. Run it with bash on a login node: it only submits jobs and returns in a few seconds; the jobs then
# run on their own and you can log off.
#
#   BATCH=/scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2 \
#   CLINICAL=/projects/$USER/HNSCC_analysis/samplesheets/master_samplesheet.csv \
#     bash run_downstream.sh
#
# Required:
#   BATCH      sarek output folder of the batch (OUTDIR of run_sarek.sh)
#   CLINICAL   master samplesheet CSV (patient_id, sex; hpv_status for the HPV table). Used by OncoKB.
# Optional:
#   SKIP=hpv_detection:msisensorpro   modules NOT to submit, ':'-separated (e.g. ones that already finished)
#   DRY_RUN=1                         print what would be submitted, submit nothing
#   FORCE=1                           submit even if the sarek run does not look finished
#   WORK=  DB=  TRANSFER=  MUSE_BATCH=  passed on to the modules that use them (see each script's header)
#
# Order (each arrow = the later job waits for the earlier one):
#   post_sarek_qc (setup) ──> tn_check               tn_check needs the somalier sites file QC setup downloads
#   coverage_qc, tp53_check, msisensorpro, hpv_detection     no dependencies
#   consensus_calls ──> figure_inputs ──> chord_hrd
#                                    └──> oncokb      (oncokb also waits for coverage_qc and tp53_check to end,
#                                                      so their tables go into the driver list)
# Not included: ascat_refit (optional diagnostic) and the figures (drawn after download, README "Figures").
#
# Each module's log is written in its own folder (WGS/<module>/), and its results in $BATCH/<module>/.
# The submitted job IDs are saved in $BATCH/downstream_jobs_<date>.tsv. Rerunning resubmits every module that is
# not in SKIP (consensus_calls skips pairs that already have output; the others redo their work).
set -euo pipefail

BATCH=${BATCH:?set BATCH= to the sarek output folder of the batch, e.g. /scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2}
BATCH=${BATCH%/}
SKIP=":${SKIP:-}:"; SKIP=${SKIP//,/:}
DRY_RUN=${DRY_RUN:-0}
FORCE=${FORCE:-0}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
NAME=$(basename "$BATCH")
WORK=${WORK:-/scratch/alpine/$USER/sarek_nextflow/$NAME/work}
SITES=${SITES:-/scratch/alpine/$USER/software/somalier/sites.hg38.vcf.gz}
export BATCH WORK

skipped() { [[ "$SKIP" == *":$1:"* ]]; }

# Per-module settings must not leak from this shell into every module (e.g. SHEET from run_sarek.sh means the
# sarek samplesheet there, but the CRAM sheet in coverage_qc/tp53_check; OUT= would send every module to one folder).
for v in OUT IN SRC STEP SHEET PAIRS SAMPLES PATIENTS; do
  if [ -n "${!v:-}" ]; then echo "note: ignoring $v=${!v} from your shell (per-module setting; run that module by hand to use it)"; fi
  unset "$v"
done

# ------------------------------------------------------------------ checks
[ -d "$BATCH" ] || { echo "ERROR: BATCH folder not found: $BATCH"; exit 1; }
problems=""
[ -d "$BATCH/variant_calling/mutect2" ]          || problems="$problems\n  no $BATCH/variant_calling/mutect2"
[ -s "$BATCH/multiqc/multiqc_report.html" ]      || problems="$problems\n  no $BATCH/multiqc/multiqc_report.html (sarek writes it at the very end)"
[ -d "$WORK" ]                                   || problems="$problems\n  sarek work dir not found: $WORK (several modules take the reference from it; set WORK=)"
if [ -n "$problems" ]; then
  echo -e "sarek does not look finished:$problems"
  [ "$FORCE" = 1 ] || { echo "Wait for sarek to finish, or set FORCE=1 to submit anyway."; exit 1; }
  echo "FORCE=1: submitting anyway"
fi
[ -d "$BATCH/variant_calling/muse" ] || [ -d "${BATCH}_muse/variant_calling/muse" ] || [ -n "${MUSE_BATCH:-}" ] \
  || echo "note: no MuSE calls found; consensus_calls will use Mutect2 + Strelka2 only (2callers mode)"

if ! skipped oncokb; then
  CLINICAL=${CLINICAL:?set CLINICAL= to the master samplesheet CSV (or SKIP=oncokb)}
  [ -s "$CLINICAL" ] || { echo "ERROR: CLINICAL not found: $CLINICAL"; exit 1; }
  for col in patient_id sex; do
    head -1 "$CLINICAL" | tr -d '\r' | tr ',' '\n' | grep -qx "$col" || { echo "ERROR: $CLINICAL has no $col column"; exit 1; }
  done
  [ -s "$HOME/.oncokb_token" ] || { echo "ERROR: no OncoKB token in ~/.oncokb_token (README, one-time setup), or SKIP=oncokb"; exit 1; }
  export CLINICAL
fi

# ------------------------------------------------------------------ submit
JOBS_TSV=$BATCH/downstream_jobs_$(date +%F).tsv
[ "$DRY_RUN" = 1 ] && JOBS_TSV=/dev/null
[ "$DRY_RUN" = 1 ] || printf 'module\tjob_id\tdepends_on\tsubmitted\n' >> "$JOBS_TSV"

# submit <module folder> <script> [dependency] -> prints the job ID (empty if skipped)
submit() {
  local mod=$1 script=$2 dep=${3:-} id
  if skipped "$mod"; then echo "  skip  $mod" >&2; return 0; fi
  [ -s "$HERE/$mod/$script" ] || { echo "ERROR: $HERE/$mod/$script not found" >&2; exit 1; }
  if [ "$DRY_RUN" = 1 ]; then
    id=dry_$mod
    echo "  (cd $mod && sbatch --parsable ${dep:+--dependency=$dep }$script)  -> $id" >&2
  else
    id=$(cd "$HERE/$mod" && sbatch --parsable ${dep:+--dependency="$dep"} "$script")
    id=${id%%;*}
    printf '%s\t%s\t%s\t%s\n' "$mod" "$id" "${dep:--}" "$(date '+%F %T')" >> "$JOBS_TSV"
    printf '  %-16s job %-10s %s\n' "$mod" "$id" "${dep:+(waits for $dep)}" >&2
  fi
  echo "$id"
}

# join dependency parts, leaving out empty job IDs: dep afterok:A afterany:B:C
dep() {
  local out="" part kind ids
  for part in "$@"; do
    kind=${part%%:*}; ids=$(echo "${part#*:}" | tr ':' '\n' | grep -v '^$' | paste -sd: - || true)
    [ -n "$ids" ] && out="${out:+$out,}$kind:$ids"
  done
  echo "$out"
}

echo "batch: $BATCH"
echo "work:  $WORK"
[ "$DRY_RUN" = 1 ] && echo "DRY RUN: nothing is submitted"
echo "submitting:"

QC=$(submit post_sarek_qc post_sarek_qc.sbatch)
if [ -s "$SITES" ]; then TN_DEP=""; else TN_DEP=$(dep "afterok:$QC"); fi
if ! skipped tn_check && skipped post_sarek_qc && [ ! -s "$SITES" ]; then
  echo "ERROR: tn_check needs $SITES, which post_sarek_qc downloads; do not skip post_sarek_qc (or set SITES=)"; exit 1
fi
TN=$(submit tn_check tn_check.sbatch "$TN_DEP")
COV=$(submit coverage_qc coverage_qc.sbatch)
TP53=$(submit tp53_check tp53_check.sbatch)
MSI=$(submit msisensorpro msisensorpro_pairs.sbatch)
HPV=$(submit hpv_detection hpv_detection.sbatch)
CONS=$(submit consensus_calls consensus_calls.sbatch)
FIG=$(submit wgs_figures figure_inputs.sbatch "$(dep "afterok:$CONS")")
OKB=$(submit oncokb oncokb.sbatch "$(dep "afterok:$FIG" "afterany:$COV:$TP53")")
CHORD=$(submit chord_hrd chord_hrd.sbatch "$(dep "afterok:$FIG")")

cat <<EOF

Submitted. Job IDs: $([ "$DRY_RUN" = 1 ] && echo "(dry run)" || echo "$JOBS_TSV")
Follow them with:  squeue -u \$USER
QC, HPV and MSI submit their own later steps (qc_*, hpv_*, msisensorpro array) as they run.
If a job fails, the jobs waiting on it stay pending with reason "DependencyNeverSatisfied": cancel them
(scancel <id>), fix the failed module, then rerun this script with the modules that already finished in SKIP=
(':'-separated), or submit the remaining modules by hand (README, section 3).
What to check in each module's output: README, section 3.
When every job has finished: BATCH=$BATCH bash collect_results.sh  (key results -> $BATCH/results/ + one download)
EOF
