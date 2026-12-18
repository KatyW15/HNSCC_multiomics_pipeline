#!/bin/bash
# Post-sarek QC for a tumor/normal WGS batch: one submission runs every QC step and builds one report.
# Works on sarek's published outputs (recalibrated CRAMs, csv/recalibrated.csv, reports/, variant_calling/);
# sarek is not rerun. Submit from this folder (it holds qc_flags.py, qc_thresholds.json, multiqc_config.yaml):
#
#   sbatch post_sarek_qc.sbatch                                   # needs BATCH (export BATCH=<sarek outdir> first)
#   BATCH=/scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2 sbatch post_sarek_qc.sbatch
#   SAMPLES=<patient>_normal_wgs,<patient>_tumor_wgs sbatch post_sarek_qc.sbatch   # quick test on a subset
#   STEP=report sbatch post_sarek_qc.sbatch                       # rebuild only the report (e.g. new thresholds)
#   STEP=report with many samples: the GATK contamination step runs one job per sample; CONTAM_JOBS=N runs N at a
#   time (N cpus, ~6N GB), e.g. 60 WGS CRAMs took over 6 h serially but under an hour with
#     sbatch --time=12:00:00 --cpus-per-task=4 --mem=24G --export=ALL,STEP=report,CONTAM_JOBS=4 post_sarek_qc.sbatch
#   It is resumable: samples that already have a contamination table are skipped (FORCE_CONTAM=1 to redo them).
#
# LOGS: a job submitted by setup writes to $OUT/logs/<step>_<jobid>.log; a step you sbatch yourself writes
# post_sarek_qc_<jobid>.log in the folder you submitted from (the #SBATCH --output above).
#
# Steps, each its own Slurm job (the first job submits the others):
#   setup     find CRAMs, reference, containers; download somalier; submit the jobs below
#   picard    array, one task per CRAM: CollectGcBiasMetrics, CollectWgsMetrics (chr1-22, MAPQ>=20, BQ>=20),
#             CollectMultipleMetrics (alignment summary + insert size)
#   somalier  genotypes at ~17k common SNPs per CRAM, then relate: tumor/normal identity, sex, contamination
#   report    qc_flags.py (pass/warn/fail against qc_thresholds.json) + one MultiQC report; runs after
#             picard and somalier finish, even if some tasks failed (missing inputs show as 'na')
# Rerunnable: finished Picard outputs and somalier extracts are reused, only missing work is done.
#
# Output in $OUT (default: qc/ inside the sarek output folder, next to sarek's reports/ and variant_calling/):
#   report/<batch>_qc_report.html   the QC report
#   report/flags/qc_summary.tsv     one row per sample: grades, values, reasons (for gating)
#   picard/<sample>/  somalier/  logs/ (all job logs + sacct.txt)  scripts/ (copies used for this run)
# Optional overrides: OUT= WORK= SAMPLES= MAX_PARALLEL= (default: no limit) PICARD_TIME=12:00:00 PICARD_MEM=12G
# Tumor/normal comes only from the batch's own csv/recalibrated.csv (status 1 = tumor) and must agree with each
# sample's name (<patient>_tumor_wgs / _normal_wgs); qc_flags.py stops the report if any sample disagrees.
# Nothing is relabelled.
#SBATCH --job-name=qc_setup
#SBATCH --partition=acpu
#SBATCH --account=amc-general
#SBATCH --qos=cpu-normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --output=post_sarek_qc_%j.log
set -euo pipefail

BATCH=${BATCH:?set BATCH= to the sarek output folder of the batch, e.g. /scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2}
NAME=$(basename "$BATCH")
OUT=${OUT:-$BATCH/qc}
WORK=${WORK:-/scratch/alpine/$USER/sarek_nextflow/$NAME/work}   # the batch's Nextflow work dir
STEP=${STEP:-setup}
SOFTWARE=/scratch/alpine/$USER/software
GATK_FALLBACK=docker://broadinstitute/gatk:4.6.1.0   # official image; includes R, which Picard's charts need
SOMALIER_VER=v0.3.7
ACCT=(--partition=acpu --account=amc-general --qos=cpu-normal)
BINDS=(-B "/scratch/alpine/$USER" -B "$(readlink -f "/scratch/alpine/$USER")")
SHEET=$BATCH/csv/recalibrated.csv   # patient,sex,status,sample,cram,crai (status 1 = tumor); not overridable

sarek_container() {  # image sarek used for a process, found via the execution trace and the task's .command.run
  local hash task
  hash=$(grep -h "$1" "$BATCH"/pipeline_info/execution_trace_*.txt | grep -w COMPLETED \
         | grep -oE '\b[0-9a-f]{2}/[0-9a-f]{6}\b' | tail -1 || true)
  if [ -n "$hash" ]; then
    task=$(ls -d "$WORK/$hash"* 2>/dev/null | head -1 || true)
    if [ -n "$task" ]; then grep -oE "[^ '\"]+\.(img|sif)" "$task/.command.run" | head -1 || true; fi
  fi
}

case "$STEP" in

# =================================================================== setup
setup)
  mkdir -p "$OUT"/{logs,scripts,ref,picard,somalier/extracted,report}
  for f in post_sarek_qc.sbatch qc_flags.py qc_thresholds.json multiqc_config.yaml; do
    cp "$SLURM_SUBMIT_DIR/$f" "$OUT/scripts/"
  done
  cd "$OUT"
  echo "batch: $BATCH"; echo "output: $OUT"

  # CRAM list (sample,recal_cram,md_cram), optionally limited to SAMPLES. The markduplicates CRAM holds every
  # read; the recalibrated one lacks reads with no position (sarek runs ApplyBQSR per interval), so mapping
  # stats (alignment summary, insert size) use the md CRAM and coverage/GC use the recalibrated CRAM.
  tail -n +2 "$SHEET" | awk -F, -v keep="${SAMPLES:-}" '
    BEGIN { n = split(keep, k, ","); for (i = 1; i <= n; i++) want[k[i]] = 1 }
    n == 0 || ($4 in want) { print $4 "," $5 }' > crams.recal.txt
  if [ -s "$BATCH/csv/markduplicates.csv" ]; then
    awk -F, 'NR == FNR { if (FNR > 1) md[$4] = $5; next } { print $0 "," (($1 in md) ? md[$1] : $2) }' \
      "$BATCH/csv/markduplicates.csv" crams.recal.txt > crams.txt
  else
    echo "WARNING: no csv/markduplicates.csv; mapping stats will use the recalibrated CRAMs"
    awk -F, '{ print $0 "," $2 }' crams.recal.txt > crams.txt
  fi
  rm crams.recal.txt
  N=$(wc -l < crams.txt)
  [ "$N" -gt 0 ] || { echo "no CRAMs selected (SAMPLES=${SAMPLES:-})"; exit 1; }
  while IFS=, read -r s c m; do
    for f in "$c" "$m"; do [ -s "$f" ] && [ -s "$f.crai" ] || { echo "missing CRAM/index: $f"; exit 1; }; done
  done < crams.txt
  echo "$N samples (recalibrated + markduplicates CRAMs)"

  # reference: a sarek task dir that staged fasta + fai + dict together (GATK tasks do). CRAMs only decode
  # against the exact reference they were written with.
  REF=
  while read -r d; do
    dir=$(dirname "$d")
    if [ -e "$dir/Homo_sapiens_assembly38.fasta" ] && [ -e "$dir/Homo_sapiens_assembly38.fasta.fai" ]; then
      for f in Homo_sapiens_assembly38.fasta Homo_sapiens_assembly38.fasta.fai Homo_sapiens_assembly38.dict; do
        ln -sf "$(readlink -f "$dir/$f")" "ref/$f"
      done
      REF=$OUT/ref/Homo_sapiens_assembly38.fasta
      break
    fi
  done < <(find "$WORK" -mindepth 3 -maxdepth 3 -name Homo_sapiens_assembly38.dict)
  [ -n "$REF" ] || { echo "no staged fasta+fai+dict found in $WORK"; exit 1; }
  echo "reference: $(readlink -f "$REF")"

  # coverage territory for CollectWgsMetrics: whole chr1-22 (Picard skips N bases itself); autosomes only so
  # X/Y dosage does not shift coverage between male and female samples
  INTERVALS=$OUT/ref/autosomes.interval_list
  awk -F'\t' '/^@/ { print }
    $1 == "@SQ" { for (i = 2; i <= NF; i++) { if ($i ~ /^SN:/) sn = substr($i, 4); if ($i ~ /^LN:/) ln = substr($i, 4) }
                  if (sn ~ /^chr([1-9]|1[0-9]|2[0-2])$/) iv = iv sn "\t1\t" ln "\t+\t" sn "\n" }
    END { printf "%s", iv }' "$OUT/ref/Homo_sapiens_assembly38.dict" > "$INTERVALS"

  # GATK/Picard: sarek's GATK4_APPLYBQSR container if it also has R, else the official GATK image
  GATK_IMG=$(sarek_container GATK4_APPLYBQSR)
  if [ -n "$GATK_IMG" ] && singularity exec "${BINDS[@]}" "$GATK_IMG" sh -c 'command -v gatk && command -v Rscript' > /dev/null 2>&1; then
    echo "GATK: sarek's container $GATK_IMG"
  else
    GATK_IMG=$SOFTWARE/gatk_4.6.1.0.sif
    echo "GATK: $GATK_FALLBACK -> $GATK_IMG"
    mkdir -p "$SOFTWARE"
    [ -s "$GATK_IMG" ] || singularity pull "$GATK_IMG" "$GATK_FALLBACK"
  fi
  singularity exec "${BINDS[@]}" "$GATK_IMG" gatk CollectWgsMetrics --version 2>&1 | tail -1 || true

  # MultiQC (+ python3 for qc_flags.py): sarek's MultiQC container
  MQC_IMG=$(sarek_container MULTIQC)
  [ -n "$MQC_IMG" ] || { echo "MultiQC container not found via $BATCH/pipeline_info"; exit 1; }
  singularity exec "${BINDS[@]}" "$MQC_IMG" multiqc --version

  # somalier static binary + hg38 sites file (chr-named, matches the GATK reference)
  get() {  # get <dest> <url> [<url> ...]: first URL that works; skipped if already downloaded
    local dest=$1; shift
    [ -s "$dest" ] && return 0
    for u in "$@"; do curl -fsSL -o "$dest.tmp" "$u" && mv "$dest.tmp" "$dest" && return 0; done
    echo "could not download $dest" >&2; return 1
  }
  mkdir -p "$SOFTWARE/somalier"
  SOM=$SOFTWARE/somalier/somalier
  SITES=$SOFTWARE/somalier/sites.hg38.vcf.gz
  get "$SOM" "https://github.com/brentp/somalier/releases/download/$SOMALIER_VER/somalier"
  chmod +x "$SOM"
  get "$SITES" "https://github.com/brentp/somalier/releases/download/$SOMALIER_VER/sites.hg38.vcf.gz" \
               "https://github.com/brentp/somalier/files/3412456/sites.hg38.vcf.gz"
  "$SOM" --version 2>&1 | head -1 || true

  printf 'GATK_IMG=%q\nMQC_IMG=%q\nREF=%q\nINTERVALS=%q\nSOM=%q\nSITES=%q\n' \
    "$GATK_IMG" "$MQC_IMG" "$REF" "$INTERVALS" "$SOM" "$SITES" > qc_env.sh

  submit() {  # submit <step> [sbatch options]: run this same script (the copy in $OUT/scripts) as <step>
    local step=$1; shift
    sbatch --parsable "${ACCT[@]}" --job-name="qc_$step" \
      --export="ALL,STEP=$step,BATCH=$BATCH,OUT=$OUT,WORK=$WORK" "$@" "$OUT/scripts/post_sarek_qc.sbatch"
  }
  PIC=$(submit picard --array="1-$N${MAX_PARALLEL:+%$MAX_PARALLEL}" --cpus-per-task=2 --mem="${PICARD_MEM:-12G}" \
        --time="${PICARD_TIME:-12:00:00}" --output="$OUT/logs/picard_%A_%a.log")
  SMJ=$(submit somalier --cpus-per-task=4 --mem=8G --time=06:00:00 --output="$OUT/logs/somalier_%j.log")
  REP=$(submit report --dependency="afterany:$PIC:$SMJ" --cpus-per-task=1 --mem=8G --time=06:00:00 \
        --output="$OUT/logs/report_%j.log")
  echo "$PIC $SMJ $REP" > logs/jobs.txt
  echo "submitted: picard array $PIC ($N tasks), somalier $SMJ, report $REP (after both)"
  echo "report will be: $OUT/report/${NAME}_qc_report.html"
  ;;

# =================================================================== picard (array task, one CRAM)
picard)
  source "$OUT/qc_env.sh"
  IFS=, read -r SAMPLE CRAM MDCRAM < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$OUT/crams.txt")
  mkdir -p "$OUT/picard/$SAMPLE"
  cd "$OUT/picard/$SAMPLE"
  MEM_GB=$(( ${SLURM_MEM_PER_NODE:-8192} / 1024 - 2 ))
  echo "$SAMPLE: $CRAM + $MDCRAM (java heap ${MEM_GB}G)"
  gatk() { singularity exec "${BINDS[@]}" "$GATK_IMG" gatk --java-options "-Xmx${MEM_GB}g" "$@"; }

  if [ -s "$SAMPLE.gc_bias.summary_metrics" ]; then echo "GC bias: already done"; else
    gatk CollectGcBiasMetrics -I "$CRAM" -R "$REF" \
      -O "$SAMPLE.gc_bias.detail_metrics" -S "$SAMPLE.gc_bias.summary_metrics" -CHART "$SAMPLE.gc_bias.pdf"
  fi
  if [ -s "$SAMPLE.wgs_metrics" ]; then echo "WGS metrics: already done"; else
    # standard algorithm: --USE_FAST_ALGORITHM crashed on batch 1 (ArrayIndexOutOfBounds in its fixed-size
    # read-length buffer, 2026-11-12)
    gatk CollectWgsMetrics -I "$CRAM" -R "$REF" -O "$SAMPLE.wgs_metrics" --INTERVALS "$INTERVALS"
  fi
  if [ -s "$SAMPLE.alignment_summary_metrics" ] && [ -s "$SAMPLE.insert_size_metrics" ]; then
    echo "alignment summary / insert size: already done"
  else
    gatk CollectMultipleMetrics -I "$MDCRAM" -R "$REF" -O "$SAMPLE" \
      --PROGRAM null --PROGRAM CollectAlignmentSummaryMetrics --PROGRAM CollectInsertSizeMetrics
  fi
  ;;

# =================================================================== somalier
somalier)
  source "$OUT/qc_env.sh"
  cd "$OUT/somalier"
  mkdir -p extracted
  extracted_file() {  # somalier names files by the CRAM SM tag (sarek: <patient>_<sample>)
    ls extracted | grep -E "(^|_)$1\.somalier$" | head -1 || true
  }

  # 1. genotypes at the sites, for CRAMs not extracted yet
  while IFS=, read -r s c m; do
    [ -n "$(extracted_file "$s")" ] || echo "$c"
  done < "$OUT/crams.txt" > to_extract.txt
  echo "$(wc -l < to_extract.txt) CRAMs to extract"
  xargs -r -P "$SLURM_CPUS_PER_TASK" -I{} "$SOM" extract -d extracted --sites "$SITES" -f "$REF" {} < to_extract.txt

  # 2. expected relationships from the samplesheet: one group (same person) per patient
  : > groups.txt; : > samples.ped
  for patient in $(tail -n +2 "$SHEET" | cut -d, -f1 | sort -u); do
    ids=()
    while IFS=, read -r pt sex status sample cram crai; do
      [ "$pt" = "$patient" ] && grep -q "^$sample," "$OUT/crams.txt" || continue
      f=$(extracted_file "$sample")
      if [ -z "$f" ]; then echo "no somalier extract for $sample" >&2; continue; fi
      ids+=("${f%.somalier}")
      case $sex in XY) code=1 ;; XX) code=2 ;; *) code=0 ;; esac
      printf '%s\t%s\t0\t0\t%s\t-9\n' "$patient" "${f%.somalier}" "$code" >> samples.ped
    done < <(tail -n +2 "$SHEET")
    if [ "${#ids[@]}" -gt 0 ]; then (IFS=,; echo "${ids[*]}") >> groups.txt; fi
  done

  # 3. relate: all-vs-all relatedness, sex, per-sample QC incl. CHARR contamination
  files=()
  while IFS= read -r id; do files+=("extracted/$id.somalier"); done < <(cut -f2 samples.ped)
  "$SOM" relate --sites "$SITES" --ped samples.ped --groups groups.txt -o somalier "${files[@]}"
  ls -lh somalier.html somalier.pairs.tsv somalier.samples.tsv
  ;;

# =================================================================== report
report)
  source "$OUT/qc_env.sh"
  S=$OUT/scripts
  # run on its own from the scripts folder (STEP=report): pick up edited thresholds/config/script
  if [ "${SLURM_SUBMIT_DIR:-}" != "$OUT" ] && [ -s "${SLURM_SUBMIT_DIR:-}/qc_thresholds.json" ]; then
    for f in qc_flags.py qc_thresholds.json multiqc_config.yaml; do cp "$SLURM_SUBMIT_DIR/$f" "$S/"; done
    echo "using scripts/thresholds from $SLURM_SUBMIT_DIR"
  fi
  mkdir -p "$OUT/report/flags"
  cd "$OUT/report"

  # job accounting (runtime/memory, failures)
  if [ -s "$OUT/logs/jobs.txt" ]; then
    read -r PIC SMJ _ < "$OUT/logs/jobs.txt"
    sacct -j "$PIC,$SMJ" --format=JobID%20,JobName%14,State,Elapsed,MaxRSS,ExitCode > "$OUT/logs/sacct.txt" || true
    echo "jobs not COMPLETED:"; grep -E '^ *[0-9_]+ ' "$OUT/logs/sacct.txt" | grep -v COMPLETED || echo "  none"
  fi

  # completeness
  missing=0
  while IFS=, read -r s c m; do
    for f in gc_bias.summary_metrics gc_bias.detail_metrics wgs_metrics alignment_summary_metrics insert_size_metrics; do
      [ -s "$OUT/picard/$s/$s.$f" ] || { echo "MISSING picard/$s/$s.$f"; missing=$((missing + 1)); }
    done
  done < "$OUT/crams.txt"
  [ -s "$OUT/somalier/somalier.pairs.tsv" ] || { echo "MISSING somalier output"; missing=$((missing + 1)); }
  echo "$missing missing outputs (missing values show as 'na' in the report)"

  echo "samplesheet: $SHEET"
  mqc() { singularity exec "${BINDS[@]}" "$MQC_IMG" "$@"; }
  gatk() { singularity exec "${BINDS[@]}" "$GATK_IMG" gatk --java-options "-Xmx4g" "$@"; }

  # 1. GATK contamination for every sample, from the pileup tables sarek's Mutect2 step wrote (one per CRAM;
  #    they do not depend on tumor/normal labels). Tumors are estimated against their matched normal, normals
  #    on their own. RESUMABLE: a sample whose contamination table is already there is skipped, so a run that
  #    hits the time limit (6 h was not enough for 60 WGS CRAMs on 2026-12-10 and 2026-12-18) can just be
  #    resubmitted. FORCE_CONTAM=1 recomputes everything.
  CT=$OUT/gatk_contamination
  if [ "${FORCE_CONTAM:-0}" = 1 ]; then rm -rf "$CT"; fi
  mkdir -p "$CT"
  # one search of the mutect2 folder for all pileup tables (a find over all of variant_calling per sample took
  # most of the 2 h limit on batch1_final, 2026-12-10)
  find "$BATCH/variant_calling/mutect2" -name "*.mutect2.pileups.table" 2>/dev/null > "$CT/pileup_tables.txt" || true
  [ -s "$CT/pileup_tables.txt" ] ||   # not where expected: one search of the whole tree instead
    find "$BATCH/variant_calling" -name "*.mutect2.pileups.table" 2>/dev/null > "$CT/pileup_tables.txt" || true
  echo "Mutect2 pileup tables found: $(wc -l < "$CT/pileup_tables.txt")"
  pileup() { grep -m1 "/$1\.mutect2\.pileups\.table$" "$CT/pileup_tables.txt" || true; }
  # CONTAM_JOBS= samples at a time (each call is single-threaded with a 4 GB heap, so N jobs need N cpus and
  # about 6N GB; the default of 1 is the old behaviour). Output goes to .tmp and is renamed, so a cancelled or
  # timed-out run never leaves a half-written table for the next run to trust.
  nskip=0; njobs=${CONTAM_JOBS:-1}
  while IFS=, read -r patient _ status sample _; do
    cut -d, -f1 "$OUT/crams.txt" | grep -qxF "$sample" || continue   # only samples in this QC run
    P=$(pileup "$sample")
    [ -n "$P" ] || { echo "no Mutect2 pileup table for $sample: GATK contamination na"; continue; }
    if [ -s "$CT/$sample.contamination.table" ] && [ -s "$CT/$sample.segments.table" ]; then
      nskip=$((nskip + 1)); continue   # finished by an earlier run
    fi
    MATCHED=()
    if [ "$status" = 1 ]; then
      N=$(awk -F, -v p="$patient" 'NR > 1 && $1 == p && $3 != 1 { print $4; exit }' "$SHEET")
      NP=$( [ -n "$N" ] && pileup "$N" || true )
      [ -n "$NP" ] && MATCHED=(-matched "$NP") || echo "no normal pileup for tumor $sample: estimated unmatched"
    fi
    while [ "$(jobs -rp | wc -l)" -ge "$njobs" ]; do wait -n 2>/dev/null || wait; done
    ( gatk CalculateContamination -I "$P" ${MATCHED[@]+"${MATCHED[@]}"} \
        -O "$CT/$sample.contamination.table.tmp" -segments "$CT/$sample.segments.table.tmp" \
        < /dev/null > "$CT/$sample.log" 2>&1 \
        && mv "$CT/$sample.contamination.table.tmp" "$CT/$sample.contamination.table" \
        && mv "$CT/$sample.segments.table.tmp" "$CT/$sample.segments.table" \
        || { echo "CalculateContamination failed for $sample (see $CT/$sample.log)"
             rm -f "$CT/$sample.contamination.table.tmp" "$CT/$sample.segments.table.tmp"; } ) &
  done < <(tail -n +2 "$SHEET")
  wait
  shopt -s nullglob; ct_done=("$CT"/*.contamination.table)
  echo "GATK contamination: ${#ct_done[@]} samples ($nskip reused from an earlier run, $njobs at a time)"

  # 2. pass/warn/fail tables
  mqc python3 "$S/qc_flags.py" --samplesheet "$SHEET" --thresholds "$S/qc_thresholds.json" --outdir flags \
    --picard "$OUT/picard" --markdup "$BATCH/reports/markduplicates" --somalier "$OUT/somalier" \
    --gatk-contam "$CT" --contamination "$BATCH/variant_calling"
  # 3. software versions for the report: sarek's own list + the tools run here
  ver() { echo "$1" | grep -oE '[0-9]+(\.[0-9]+)+' | head -1 || true; }
  GATK_V=$(singularity exec "${BINDS[@]}" "$GATK_IMG" gatk --version 2>/dev/null || true)
  {
    echo "post-sarek QC:"
    echo "  GATK: \"$(ver "$(echo "$GATK_V" | grep -i 'GATK')")\""
    echo "  Picard: \"$(ver "$(echo "$GATK_V" | grep -i 'Picard')")\""
    echo "  somalier: \"$(ver "$("$SOM" --version 2>&1 | head -1)")\""
  } > flags/post_sarek_qc_mqc_versions.yml
  SAREK_VERSIONS=()
  [ -s "$BATCH/pipeline_info/nf_core_sarek_software_mqc_versions.yml" ] \
    && SAREK_VERSIONS=("$BATCH/pipeline_info/nf_core_sarek_software_mqc_versions.yml")

  # 4. one MultiQC report
  mqc multiqc --force --config "$S/multiqc_config.yaml" --title "$NAME WGS QC" --filename "${NAME}_qc_report.html" \
    --outdir "$OUT/report" \
    --module custom_content --module picard --module mosdepth --module samtools --module somalier \
    "$BATCH/reports/markduplicates" "$BATCH/reports/mosdepth" "$BATCH/reports/samtools" \
    "$OUT/picard" "$OUT/somalier" flags ${SAREK_VERSIONS[@]+"${SAREK_VERSIONS[@]}"}

  # names check: every sample's tumor/normal word matches its type, and Picard's section shows the same
  # sample (same mean coverage) as the QC tables
  D=$OUT/report/${NAME}_qc_report_data
  awk -F'\t' 'NR > 1 && (($2 == "tumor" && $1 ~ /_normal(_|$)/) || ($2 == "normal" && $1 ~ /_tumor(_|$)/)) { bad = bad " " $1 }
    END { print (bad ? "NAME CHECK FAILED, type does not match name:" bad : "name check (types): ok") }' \
    "$D/multiqc_qc_verdict_table.txt"
  awk -F'\t' 'FNR == 1 { for (i = 1; i <= NF; i++) if ($i == "MEAN_COVERAGE") col = i; next }
    NR == FNR { q[$1] = $col; next }
    ($1 in q) && q[$1] != "na" && ($col - q[$1] > 0.15 || q[$1] - $col > 0.15) { bad = bad " " $1 }
    END { print (bad ? "NAME CHECK FAILED, Picard values sit under another sample:" bad : "name check (Picard): ok") }' \
    flags/qc_summary.tsv "$D/multiqc_picard_wgsmetrics.txt"
  echo "overall: $(tail -n +2 flags/qc_summary.tsv | cut -f4 | sort | uniq -c | tr -s ' \n' ' ')"
  ls -lh "$OUT/report/${NAME}_qc_report.html" "$OUT/report/flags/qc_summary.tsv"
  ;;

*) echo "unknown STEP=$STEP (setup|picard|somalier|report)"; exit 1 ;;
esac
