#!/bin/bash
# nf-core/sarek 3.9.0 on one batch of tumor/normal WGS pairs, from FASTQ to annotated somatic calls, on Alpine.
# Based on run_sarek_HNSCC_batch1_final.sh (batch 1, Nov-Dec 2026), with MuSE added to --tools.
#
# Run it with bash, in a tmux session on Alpine's persistence1 node (the Nextflow head must stay alive for days;
# it submits every task to Slurm itself):
#   tmux new -s sarek_<batch>
#   NAME=batch2 SHEET=/projects/$USER/HNSCC_analysis/samplesheets/batch2_sarek.csv \
#     bash run_sarek.sh 2>&1 | tee -a /scratch/alpine/$USER/HNSCC_analysis/slurm_out/sarek_batch2_$(date +%F).log
# Detach with Ctrl-b d; reattach with `tmux attach -t sarek_<batch>`. Running the same command again resumes
# (same launch and work folders); it refuses to resume with a different samplesheet.
#
# Required:
#   NAME    batch name; used for every folder below (e.g. batch2)
#   SHEET   sarek samplesheet: patient,sex,status,sample,lane,fastq_1,fastq_2 (status 1 = tumor, 0 = normal;
#           sample = <patient>_tumor_wgs / <patient>_normal_wgs). Made by make_sarek_samplesheet.py.
# Optional:
#   TOOLS=mutect2,strelka,muse,ascat,cnvkit,controlfreec,manta,vep   (see README: why not msisensorpro)
#   LIBRARY_PARITY=odd_normal   cross-check status against the sequencing core's library number in the FASTQ name
#                               (batch 1: odd library = normal). Set LIBRARY_PARITY= (empty) if a batch is numbered
#                               differently; the other checks still run.
#   OUTDIR=/scratch/alpine/$USER/HNSCC_analysis/1_WGS/$NAME     results (BATCH= for every downstream script)
#   WORKDIR=/scratch/alpine/$USER/sarek_nextflow/$NAME/work     Nextflow work dir (several TB; delete when done)
#   LAUNCH=/projects/$USER/HNSCC_analysis/runs/$NAME             .nextflow/ history and -resume cache index
#   PYFIX=/projects/$USER/software/py_sitecustomize              Manta/Strelka fixes (installed from conf/)
#
# Tumor/normal labels: this script only CHECKS the samplesheet and never changes it. If a check fails, fix the
# samplesheet (batch 1's sample key had the Tumor/Normal column reversed for every WGS library; see README).
#SBATCH -J sarek
#SBATCH --partition acpu
#SBATCH --account=amc-general
#SBATCH -t 7-00:00:00
#SBATCH --qos=cpu-long
#SBATCH -n 1 -c 2
#SBATCH --mem=20GB
set -euo pipefail

NAME=${NAME:?set NAME= (batch name, e.g. batch2)}
SHEET=${SHEET:?set SHEET= (sarek samplesheet CSV)}
TOOLS=${TOOLS:-mutect2,strelka,muse,ascat,cnvkit,controlfreec,manta,vep}
LIBRARY_PARITY=${LIBRARY_PARITY-odd_normal}
OUTDIR=${OUTDIR:-/scratch/alpine/$USER/HNSCC_analysis/1_WGS/$NAME}
WORKDIR=${WORKDIR:-/scratch/alpine/$USER/sarek_nextflow/$NAME/work}
LAUNCH=${LAUNCH:-/projects/$USER/HNSCC_analysis/runs/$NAME}
PYFIX=${PYFIX:-/projects/$USER/software/py_sitecustomize}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
CONF=$HERE/conf

# ------------------------------------------------------------------ samplesheet checks (read-only)
[ -s "$SHEET" ] || { echo "samplesheet not found: $SHEET"; exit 1; }
echo "samplesheet: $SHEET (md5 $(md5sum < "$SHEET" | cut -c1-32))"
[ "$(head -1 "$SHEET" | tr -d '\r')" = "patient,sex,status,sample,lane,fastq_1,fastq_2" ] \
  || { echo "unexpected header: $(head -1 "$SHEET")"; exit 1; }
if grep -q $'\r' "$SHEET"; then echo "samplesheet has Windows line endings (\\r); save it with Unix line endings"; exit 1; fi

awk -F, -v parity="$LIBRARY_PARITY" '
  NR == 1 { next }
  NF != 7 { err = err "\n  line " NR ": " NF " columns, expected 7"; next }
  {
    p = $1; sex = $2; st = $3; s = $4
    if (st != "0" && st != "1")              err = err "\n  " s ": status \"" st "\" (must be 0 = normal, 1 = tumor)"
    if (sex != "XX" && sex != "XY")          err = err "\n  " s ": sex \"" sex "\" (must be XX or XY)"
    if (index(s, p "_") != 1)                err = err "\n  " s ": does not start with its patient " p
    if (st == "1" && s !~ /_tumor_wgs$/)     err = err "\n  " s ": status 1 (tumor) but the name does not end in _tumor_wgs"
    if (st == "0" && s !~ /_normal_wgs$/)    err = err "\n  " s ": status 0 (normal) but the name does not end in _normal_wgs"
    if (seen_s[s]++)                         err = err "\n  " s ": sample listed twice (one lane per sample expected)"
    for (i = 6; i <= 7; i++) if (seen_f[$i]++) err = err "\n  " $i ": FASTQ used twice"
    if ($6 == $7)                            err = err "\n  " s ": fastq_1 and fastq_2 are the same file"
    if (parity != "") {
      f = $6; sub(/.*\//, "", f)                      # e.g. 19118D-08-59_S0_L001_R1_001.fastq.gz -> library 59
      if (match(f, /^[^-]+-[^-]+-[0-9]+_/)) {
        lib = substr(f, 1, RLENGTH - 1); sub(/.*-/, "", lib); lib += 0
        want = (lib % 2 == 1) ? "0" : "1"             # odd = normal, even = tumor
        if (st != want) err = err "\n  " s ": library " lib " (" ((lib % 2) ? "odd = normal" : "even = tumor") ") but status " st
      } else err = err "\n  " s ": cannot read the library number from " f " (set LIBRARY_PARITY= to skip this check)"
    }
    n[p]++; t[p] += st
    if (!(p in sx)) sx[p] = sex; else if (sx[p] != sex) err = err "\n  patient " p ": tumor and normal have different sex"
  }
  END {
    for (p in n) {
      if (n[p] != 2 || t[p] != 1) err = err "\n  patient " p ": " n[p] " rows with " t[p] " tumor(s); expected 1 tumor + 1 normal"
    }
    if (err) { print "SAMPLESHEET CHECK FAILED (the sheet is not changed by this script; fix it and rerun):" err; exit 1 }
    printf "samplesheet checks: ok (%d patients, %d samples; names, status%s and sex agree)\n",
           length(n), NR - 1, (parity != "" ? ", FASTQ library numbers" : "")
  }' "$SHEET"

missing=0
while IFS=, read -r _ _ _ s _ r1 r2; do
  for f in "$r1" "$r2"; do [ -r "$f" ] && [ -s "$f" ] || { echo "  $s: FASTQ missing or unreadable: $f"; missing=1; }; done
done < <(tail -n +2 "$SHEET")
[ "$missing" = 0 ] || { echo "FASTQ check failed"; exit 1; }
echo "FASTQs: all present"

# ------------------------------------------------------------------ Manta/Strelka fixes + configs
# sitecustomize.py: pyflow (Manta, Strelka) hangs on a localhost SMTP probe on Alpine nodes; this makes it fail fast.
# manta_minEdgeObs4.ini: Manta's default config with minEdgeObservations = 4 (slowest batch-1 pair: 74 h -> 22 h).
mkdir -p "$PYFIX"
for f in sitecustomize.py manta_minEdgeObs4.ini; do
  if [ ! -s "$PYFIX/$f" ]; then
    [ -s "$CONF/$f" ] || { echo "$CONF/$f missing (see README, 'One-time setup')"; exit 1; }
    cp "$CONF/$f" "$PYFIX/$f"; echo "installed $PYFIX/$f"
  elif [ -s "$CONF/$f" ] && ! cmp -s "$CONF/$f" "$PYFIX/$f"; then
    echo "WARNING: $PYFIX/$f differs from $CONF/$f (using $PYFIX/$f)"
  fi
done
grep -q '^minEdgeObservations *= *4' "$PYFIX/manta_minEdgeObs4.ini" \
  || { echo "$PYFIX/manta_minEdgeObs4.ini does not set minEdgeObservations = 4"; exit 1; }

mkdir -p "$OUTDIR" "$LAUNCH" "$(dirname "$WORKDIR")" "/projects/$USER/singularity_images"
# configs: templates in conf/, rendered with this user's paths into the output folder (the copies the run uses)
sed "s|@USER@|$USER|g" "$CONF/alpine.config" > "$OUTDIR/nextflow_config_used.config"
sed "s|@PYFIX@|$PYFIX|g" "$CONF/sarek_overrides.config" > "$OUTDIR/sarek_overrides_used.config"
if grep -q '@[A-Z]*@' "$OUTDIR/nextflow_config_used.config" "$OUTDIR/sarek_overrides_used.config"; then
  echo "unrendered placeholder left in the configs"; exit 1
fi
echo "configs: $OUTDIR/nextflow_config_used.config + $OUTDIR/sarek_overrides_used.config"

# a resumed run must use exactly the samplesheet it started with
if [ -e "$OUTDIR/samplesheet_used.csv" ]; then
  cmp -s "$SHEET" "$OUTDIR/samplesheet_used.csv" \
    || { echo "$SHEET differs from the one this run started with ($OUTDIR/samplesheet_used.csv); refusing to resume"; exit 1; }
  echo "resuming $NAME"
else
  cp "$SHEET" "$OUTDIR/samplesheet_used.csv"
  echo "new run $NAME"
fi
cp "${BASH_SOURCE[0]}" "$OUTDIR/run_script_used.sh"
echo "$TOOLS" > "$OUTDIR/tools_used.txt"

# ------------------------------------------------------------------ sarek
cd "$LAUNCH"
module load nextflow/25.10.2
nextflow -version

export NXF_WORK="$WORKDIR"
export NXF_TEMP="$(dirname "$WORKDIR")/tmp"
export NXF_HOME="/projects/$USER/software/nextflow_config"
export _JAVA_OPTIONS="-XX:+PerfDisableSharedMem -Xmx16G"   # PerfDisableSharedMem: JVM shared-memory issue on Alpine
export TMPDIR=/scratch/alpine/$USER/tmp TEMP=/scratch/alpine/$USER/tmp TMP=/scratch/alpine/$USER/tmp
export SINGULARITY_CACHEDIR=/projects/$USER/container_cache SINGULARITY_TMPDIR=/projects/$USER/container_cache/tmp
export APPTAINER_CACHEDIR=/projects/$USER/container_cache APPTAINER_TMPDIR=/projects/$USER/container_cache/tmp
mkdir -p "$NXF_TEMP" "$TMPDIR" "$SINGULARITY_TMPDIR"

nextflow run nf-core/sarek -r 3.9.0 \
  -profile singularity \
  -c "$OUTDIR/nextflow_config_used.config" \
  -c "$OUTDIR/sarek_overrides_used.config" \
  -w "$WORKDIR" \
  --input "$OUTDIR/samplesheet_used.csv" \
  --outdir "$OUTDIR" \
  --genome GATK.GRCh38 \
  --trim_fastq \
  --tools "$TOOLS" \
  --vep_include_fasta \
  -resume

echo
echo "sarek finished: $OUTDIR"
echo "Next (README, step 3): export BATCH=$OUTDIR and run the downstream modules."
