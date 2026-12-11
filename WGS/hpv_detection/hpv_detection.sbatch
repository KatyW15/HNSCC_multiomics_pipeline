#!/bin/bash
# HPV detection from WGS (prototype of the WGS branch of HPV_DETECTION): VIRUSBreakend (GRIDSS suite) on every
# tumor AND normal CRAM. Gives the HPV type, viral load and genome coverage, and the HPV integration breakpoints
# in the human genome. Works on sarek's CRAMs; sarek is not rerun, nothing depends on the tumor/normal labels
# except the "tissue" column of the final tables. Submit from this folder:
#
#   sbatch hpv_detection.sbatch                                   # needs BATCH (export BATCH=<sarek outdir> first)
#   sbatch --export=ALL,SAMPLES=<patient1>_tumor_wgs:<patient2>_tumor_wgs hpv_detection.sbatch   # quick test on a subset
#   sbatch --export=ALL,STEP=merge hpv_detection.sbatch           # rebuild only the cohort tables
# Pass variables with --export=ALL,VAR=value (as in ascat_refit.sbatch). Separate list items with ':' -- sbatch
# splits --export at every comma, so SAMPLES=a,b would arrive as SAMPLES=a (seen 2026-12-04).
#
# Steps, each its own Slurm job (the first job submits the others):
#   setup   CRAM list, GRIDSS container, VIRUSBreakend database (one-time ~54 GB download), host reference with
#           a bwa index (reused from sarek's work dir), a CRAM reference cache; then submits:
#   vb      array, one task per CRAM: virusbreakend. Task 1 runs alone first (it also prepares GRIDSS's reference
#           cache files, which later tasks share), the rest start when it succeeded
#   merge   cohort tables (formats below); runs after the array, even if some tasks failed
# Rerunnable: samples with a finished summary are skipped.
#
# Input CRAMs: sarek's MARKDUPLICATES CRAMs (csv/markduplicates_no_table.csv), not the recalibrated ones: sarek's
# recalibrated CRAMs lose read pairs with no genomic position, and pairs where both mates are viral are exactly
# those. Tumor/normal comes from that same sheet's status column (1 = tumor) and must agree with the sample
# name (<patient>_tumor_wgs / _normal_wgs); setup stops if any sample disagrees. Nothing is relabelled.
#
# Output in $OUT (default: hpv/ inside the sarek output folder):
#   samples/<sample>/<sample>.virusbreakend.vcf(.summary.tsv)   VIRUSBreakend output per CRAM
#   hpv_summary.tsv        one row per CRAM: patient, sample (tumor/normal), sample_id, hpv_type, hpv_reads,
#                          total_reads, hpv_rpm, coverage_pct, hpv_depth, human_depth, hpv_copies_per_genome,
#                          n_integrations (HPV calls in hpv_integrations.tsv), qc_status, other_viruses,
#                          n_integrations_all (every HPV call) (input for wgs_figures.R hpv=). hpv_type none = no
#                          HPV found; with qc_status NO_VIRUS no virus at all reached virusbreakend's minimum
#                          (50 reads, 10% of its genome covered), so a trace below that is possible;
#                          NA + NO_RESULT = that CRAM's task failed
#   hpv_integrations.tsv   integration breakpoints with >= INT_MIN_SUPPORT fragments and host MAPQ >= INT_MIN_MAPQ
#                          (any FILTER): patient, sample, sample_id, chrom, pos, hpv_type (virus), hpv_pos, support
#                          (fragments: BVF), qual, host_mapq, filter  (_all.tsv: every call)
#   all_viruses.tsv        every virus VIRUSBreakend reported (contaminants, other viruses), per CRAM
#   logs/  scripts/
# Optional overrides: OUT= WORK= SAMPLES= MAX_PARALLEL= DB= (VIRUSBreakend database folder)
#   VB_TIME=12:00:00 VB_MEM=72G VB_CPUS=8   INT_MIN_SUPPORT=5 INT_MIN_MAPQ=30 (integration calls kept; merge)
# Resources: the Kraken2 database is loaded into memory (~54 GB), hence 72G per task; ~1-3 h per 22x CRAM.
# The database lives on scratch by default, which Alpine purges after 90 days of no access; copy it to
# PetaLibrary (and set DB=) if it should be kept.
#SBATCH --job-name=hpv_setup
#SBATCH --partition=acpu
#SBATCH --account=amc-general
#SBATCH --qos=cpu-normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=hpv_detection_%j.log
set -euo pipefail

BATCH=${BATCH:?set BATCH= to the sarek output folder of the batch, e.g. /scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2}
NAME=$(basename "$BATCH")
OUT=${OUT:-$BATCH/hpv}
WORK=${WORK:-/scratch/alpine/$USER/sarek_nextflow/$NAME/work}   # the batch's Nextflow work dir (reference, bwa index)
STEP=${STEP:-setup}
SOFTWARE=/scratch/alpine/$USER/software
GRIDSS_VER=2.13.2
GRIDSS_IMG=$SOFTWARE/gridss_$GRIDSS_VER.sif
DB=${DB:-$SOFTWARE/virusbreakend/virusbreakenddb_20210401}
DB_URL=https://virusbreakend.s3.us-east-2.amazonaws.com/virusbreakenddb_20210401.tar.gz
VBREF=$SOFTWARE/virusbreakend/host_ref     # GATK GRCh38 (the CRAMs' reference) + bwa index + GRIDSS cache files
REFCACHE=$SOFTWARE/virusbreakend/ref_cache  # htslib CRAM reference cache (md5-named contigs)
ACCT=(--partition=acpu --account=amc-general --qos=cpu-normal)
binds() {  # bind every top-level location the job touches (scratch, plus the database if it lives elsewhere)
  local d out=(-B "/scratch/alpine/$USER" -B "$(readlink -f "/scratch/alpine/$USER")")
  for d in "$DB" "$WORK"; do
    d=$(readlink -f "$d" 2>/dev/null || echo "$d")
    case $d in /scratch/alpine/*|"$(readlink -f "/scratch/alpine/$USER")"*) ;; *) out+=(-B "$(dirname "$d")") ;; esac
  done
  printf '%s\n' "${out[@]}"
}
BINDS=(); while IFS= read -r b; do BINDS+=("$b"); done < <(binds)
export REF_PATH="$REFCACHE/%2s/%2s/%s" REF_CACHE="$REFCACHE/%2s/%2s/%s"   # htslib finds CRAM reference here
# Alpine's login profile exports a bash function "which" (RHEL which2.sh: calls which --tty-only --read-alias ...).
# Singularity passes it into the container, where Ubuntu's which rejects those options ("Illegal option --"), so
# virusbreakend's "which kraken2" fails and it reports kraken2 missing. Drop the function before any container call.
unset -f which 2>/dev/null || true
# The GRIDSS 2.13.2 container has no "bc", which virusbreakend uses for two QC checks while writing the summary
# (LOW_VIRAL_COVERAGE, UNCLEAR_TAXID_ASSIGNMENT); without it both silently pass (seen 2026-12-04). A small
# stand-in that evaluates the comparison with awk goes first on the container's PATH (written by setup).
BCSHIM=$SOFTWARE/virusbreakend/bin
export SINGULARITYENV_PREPEND_PATH=$BCSHIM APPTAINERENV_PREPEND_PATH=$BCSHIM
gx() { singularity exec "${BINDS[@]}" "$GRIDSS_IMG" "$@"; }
# virusbreakend's early exits when no virus is good enough to analyse (grep -E): no virus with >= 50 reads, or
# none whose reads cover >= 10% of its genome (one batch-1 normal, 2026-12-07)
NOVIRUS_MSG="No viral sequences (supported by|with) at least"
# integration calls counted as real (hpv_integrations.tsv, n_integrations): at least this many supporting fragments
# and a host-side mapping quality at least this high, whatever VIRUSBreakend's FILTER says. Its PASS is very strict
# (8 of 527 calls in batch1_final; a 297-fragment junction failed on ASSEMBLY_BIAS alone). At 5 / 30 the clinically
# HPV- tumors have 0 calls; 3 fragments let 1-2 calls through in some of them
INT_MIN_SUPPORT=${INT_MIN_SUPPORT:-5}
INT_MIN_MAPQ=${INT_MIN_MAPQ:-30}

case "$STEP" in

# =================================================================== setup
setup)
  mkdir -p "$OUT"/{logs,scripts,samples} "$SOFTWARE/virusbreakend"
  cp "$SLURM_SUBMIT_DIR/hpv_detection.sbatch" "$OUT/scripts/"
  cd "$OUT"
  echo "batch: $BATCH"; echo "output: $OUT"

  # sample list: sample,patient,tissue,cram  (sarek's markduplicates CRAM list: patient,sex,status,sample,cram,crai;
  # markduplicates CRAMs hold every read, incl. unplaced pairs). Status and name must agree; never relabelled.
  # sarek writes markduplicates_no_table.csv as soon as MarkDuplicates is done for every sample (seen in
  # batch1_final); markduplicates.csv (same first six columns, plus the recalibration table) only later, if at all
  SHEET=$BATCH/csv/markduplicates_no_table.csv
  [ -s "$SHEET" ] || SHEET=$BATCH/csv/markduplicates.csv
  [ -s "$SHEET" ] || { echo "no markduplicates_no_table.csv or markduplicates.csv in $BATCH/csv"; exit 1; }
  echo "CRAM list: $SHEET"
  awk -F, -v keep="${SAMPLES:-}" '
    BEGIN { n = split(keep, k, /[,:]/); for (i = 1; i <= n; i++) want[k[i]] = 1 }
    FNR == 1 { next }
    { t = ($3 == "1") ? "tumor" : ($3 == "0") ? "normal" : "?"
      if ($4 !~ ("_" t "_wgs$")) { bad = bad " " $4 "(status " $3 ")"; next } }
    n == 0 || ($4 in want) { print $4 "," $1 "," t "," $5 }
    END { if (bad) { print "status/name mismatch in " FILENAME ":" bad > "/dev/stderr"; exit 1 } }' \
    "$SHEET" > samples.txt || { echo "stopping: tumor/normal status does not match sample names"; exit 1; }
  N=$(wc -l < samples.txt)
  [ "$N" -gt 0 ] || { echo "no CRAMs selected (SAMPLES=${SAMPLES:-})"; exit 1; }
  while IFS=, read -r s p t c; do
    [ -s "$c" ] && { [ -s "$c.crai" ] || [ -s "${c%.cram}.crai" ]; } || { echo "missing CRAM/index: $c"; exit 1; }
  done < samples.txt
  echo "$N CRAMs: $(cut -d, -f3 samples.txt | sort | uniq -c | tr -s ' \n' ' ')"

  # GRIDSS container (includes virusbreakend, kraken2, RepeatMasker, bwa, samtools, bcftools)
  [ -s "$GRIDSS_IMG" ] || singularity pull "$GRIDSS_IMG" "docker://gridss/gridss:$GRIDSS_VER"
  JAR=$(gx sh -c 'ls /opt/gridss/gridss*jar-with-dependencies.jar 2>/dev/null | head -1' || true)
  [ -n "$JAR" ] || { echo "GRIDSS jar not found in $GRIDSS_IMG"; exit 1; }
  echo "GRIDSS: $GRIDSS_IMG ($JAR)"
  # bc stand-in: virusbreakend only pipes comparisons to bc ("x < y", "( 100 * a / b ) < t") and tests for 1
  mkdir -p "$BCSHIM"
  cat > "$BCSHIM/bc" <<'BC'
#!/bin/sh
# stand-in for bc (missing from the GRIDSS container): prints 1 if the comparison on stdin is true, else 0
e=$(cat)
awk "BEGIN { print (($e) ? 1 : 0) }"
BC
  chmod +x "$BCSHIM/bc"
  [ "$(gx bash -c 'echo "96.5 < 50" | bc; echo " ( 100 * 59 / 100 ) < 60 " | bc' | tr -d '\n')" = "01" ] \
    || { echo "bc stand-in in $BCSHIM does not work inside the container"; exit 1; }
  # checked the way virusbreakend itself checks (bash + which), so environment problems show up here
  for t in virusbreakend kraken2 gridss gridss_annotate_vcf_kraken2 gridss_annotate_vcf_repeatmasker RepeatMasker \
           bwa samtools bcftools java Rscript bc; do
    gx bash -c "which $t" > /dev/null || { echo "$t not found by 'which' in $GRIDSS_IMG"; exit 1; }
  done

  # host reference: the GATK GRCh38 the CRAMs were written with (fasta + fai + dict staged by a sarek GATK task)
  mkdir -p "$VBREF"
  REF=$VBREF/Homo_sapiens_assembly38.fasta
  if [ ! -e "$REF" ]; then
    while read -r d; do
      dir=$(dirname "$d")
      if [ -e "$dir/Homo_sapiens_assembly38.fasta" ] && [ -e "$dir/Homo_sapiens_assembly38.fasta.fai" ]; then
        for f in Homo_sapiens_assembly38.fasta Homo_sapiens_assembly38.fasta.fai Homo_sapiens_assembly38.dict; do
          ln -sf "$(readlink -f "$dir/$f")" "$VBREF/$f"
        done
        break
      fi
    done < <(find "$WORK" -mindepth 3 -maxdepth 3 -name Homo_sapiens_assembly38.dict)
  fi
  [ -e "$REF" ] || { echo "no staged fasta+fai+dict found in $WORK"; exit 1; }
  echo "reference: $(readlink -f "$REF")"
  # bwa index: sarek aligned with bwa-mem against iGenomes' GATK BWAIndex; reuse it (iGenomes names the files
  # <fasta>.64.bwt etc., GRIDSS expects <fasta>.bwt), else build one (~1.5 h)
  if [ ! -e "$REF.bwt" ]; then
    bwt=$(find "$WORK" -mindepth 3 -maxdepth 5 -name 'Homo_sapiens_assembly38.fasta*.bwt' 2>/dev/null | head -1 || true)
    if [ -n "$bwt" ]; then
      pre=$(readlink -f "$bwt"); pre=${pre%.bwt}
      for e in amb ann bwt pac sa; do ln -sf "$pre.$e" "$REF.$e"; done
      echo "bwa index: reusing $pre.*"
    else
      echo "bwa index: none in $WORK, building one"
      gx bwa index "$REF"
    fi
  fi
  for e in amb ann bwt pac sa; do [ -s "$REF.$e" ] || { echo "bwa index file missing: $REF.$e"; exit 1; }; done

  # CRAM reference cache for htslib (gridsstools reads the CRAMs with htslib, which does not take the
  # reference as an argument): one md5-named file per contig, the layout of samtools' seq_cache_populate.pl
  if [ ! -s "$REFCACHE/.done" ]; then
    echo "building CRAM reference cache"
    rm -rf "$REFCACHE"; mkdir -p "$REFCACHE/tmp"
    awk -v d="$REFCACHE/tmp" '/^>/ { if (f) close(f); f = d "/" (++n) ".seq"; printf "" > f; next }
                               { printf "%s", toupper($0) > f }' "$(readlink -f "$REF")"
    for f in "$REFCACHE"/tmp/*.seq; do
      m=$(md5sum < "$f" | cut -c1-32)
      mkdir -p "$REFCACHE/${m:0:2}/${m:2:2}"; mv "$f" "$REFCACHE/${m:0:2}/${m:2:2}/${m:4}"
    done
    rmdir "$REFCACHE/tmp"
    echo "$(find "$REFCACHE" -type f | wc -l) contigs" > "$REFCACHE/.done"
  fi
  echo "CRAM reference cache: $REFCACHE ($(cat "$REFCACHE/.done"))"
  # check: htslib can decode a CRAM with only the cache (no reference argument)
  first=$(head -1 samples.txt | cut -d, -f4)
  gx samtools view -c "$first" chr1:1000000-1001000 > /dev/null \
    || { echo "htslib cannot decode $first with the reference cache"; exit 1; }

  # VIRUSBreakend database (prebuilt, 2021-04-01; ~54 GB, streamed straight into place)
  if [ ! -s "$DB/hash.k2d" ]; then
    echo "downloading VIRUSBreakend database to $DB"
    rm -rf "$DB.partial"; mkdir -p "$DB.partial"
    curl -fsSL "$DB_URL" | tar -xz -C "$DB.partial"
    k=$(find "$DB.partial" -name hash.k2d | head -1)
    [ -n "$k" ] || { echo "download has no hash.k2d"; exit 1; }
    rm -rf "$DB"; mv "$(dirname "$k")" "$DB"; rm -rf "$DB.partial"
  fi
  for f in hash.k2d taxo.k2d opts.k2d seqid2taxid.map taxid10239.nbr; do
    [ -s "$DB/$f" ] || { echo "database incomplete: $DB/$f missing (delete $DB and rerun setup)"; exit 1; }
  done
  echo "database: $DB ($(du -sh "$DB" | cut -f1))"

  printf 'REF=%q\nJAR=%q\n' "$REF" "$JAR" > hpv_env.sh

  submit() {  # submit <step> [sbatch options]: run this same script (the copy in $OUT/scripts) as <step>
    local step=$1; shift
    sbatch --parsable "${ACCT[@]}" --job-name="hpv_$step" \
      --export="ALL,STEP=$step,BATCH=$BATCH,OUT=$OUT,WORK=$WORK,DB=$DB" "$@" \
      "$OUT/scripts/hpv_detection.sbatch"
  }
  VBOPT=(--cpus-per-task="${VB_CPUS:-8}" --mem="${VB_MEM:-72G}" --time="${VB_TIME:-12:00:00}"
         --output="$OUT/logs/vb_%A_%a.log")
  J1=$(submit vb --array=1 "${VBOPT[@]}")
  JOBS=$J1
  if [ "$N" -gt 1 ]; then
    J2=$(submit vb --array="2-$N${MAX_PARALLEL:+%$MAX_PARALLEL}" --dependency="afterok:$J1" "${VBOPT[@]}")
    JOBS=$J1:$J2
  fi
  JM=$(submit merge --dependency="afterany:$JOBS" --cpus-per-task=1 --mem=4G --time=01:00:00 \
       --output="$OUT/logs/merge_%j.log")
  echo "$JOBS $JM" > logs/jobs.txt
  echo "submitted: virusbreakend task 1 ($J1), tasks 2-$N (${J2:-none}, after task 1 succeeds), merge $JM"
  echo "if task 1 fails, the others wait forever (dependency never satisfied): scancel ${J2:-} $JM, fix, resubmit"
  ;;

# =================================================================== vb (array task, one CRAM)
vb)
  source "$OUT/hpv_env.sh"
  IFS=, read -r S PT TISSUE CRAM < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$OUT/samples.txt")
  D=$OUT/samples/$S
  mkdir -p "$D/tmp"
  cd "$D"
  if [ -s "$S.virusbreakend.vcf.summary.tsv" ] || [ -e "$S.no_virus" ]; then echo "$S: already done"; exit 0; fi
  echo "$S ($PT, $TISSUE): $CRAM"
  export TMPDIR=$D/tmp
  gx virusbreakend --kraken2db "$DB" --reference "$REF" --jar "$JAR" --threads "$SLURM_CPUS_PER_TASK" \
    --workingdir "$D" --output "$D/$S.virusbreakend.vcf" "$CRAM"
  # virusbreakend can exit 0 after a configuration error; only a summary file counts as success, except when
  # no virus reached its 50-read / 10%-coverage minimum: then it stops early without a summary (17 of 60 CRAMs, 2026-12-07).
  # That is a finished result (no virus), recorded as $S.no_virus so merge reports "none" and reruns skip it
  if [ ! -s "$S.virusbreakend.vcf.summary.tsv" ]; then
    if grep -qsE "$NOVIRUS_MSG" "$OUT/logs/vb_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log"; then
      echo "$S: no virus with enough reads/coverage (recorded in $D/$S.no_virus)"; date > "$S.no_virus"; rm -rf "$D/tmp"; exit 0
    fi
    echo "$S: no summary produced, see the virusbreakend log above"; exit 1
  fi
  rm -rf "$D/tmp"
  echo "--- summary"; column -t -s $'\t' "$S.virusbreakend.vcf.summary.tsv" | cut -c1-250 || true
  ;;

# =================================================================== merge (cohort tables)
merge)
  cd "$OUT"
  [ -s samples.txt ] || { echo "no samples.txt: run setup first"; exit 1; }
  # all_viruses.tsv: every summary row with sample/patient/tissue in front
  # no_virus.txt: CRAMs where virusbreakend finished but found no virus to analyse. Known from the .no_virus
  # marker the vb step writes, or (runs before 2026-12-07, no marker) from virusbreakend's message in the task log
  first=1; : > all_viruses.tsv; : > no_virus.txt
  while IFS=, read -r S PT TISSUE CRAM; do
    f=samples/$S/$S.virusbreakend.vcf.summary.tsv
    if [ ! -s "$f" ]; then
      if [ -e "samples/$S/$S.no_virus" ] ||
         grep -ls "^$S (" logs/vb_*.log | xargs -r grep -lsE "$NOVIRUS_MSG" | grep -q .; then
        echo "$S" >> no_virus.txt; echo "$S: no virus with enough reads/coverage"
      else
        echo "$S: no VIRUSBreakend summary (task failed or still running)"
      fi
      continue
    fi
    awk -F'\t' -v OFS='\t' -v s="$S" -v p="$PT" -v t="$TISSUE" -v hdr="$first" '
      FNR == 1 { if (hdr == 1) print "sample_id", "patient", "tissue", $0; next } { print s, p, t, $0 }' "$f" >> all_viruses.tsv
    first=0
  done < samples.txt

  # per CRAM: the papillomavirus with the most reads (none if no HPV), with load relative to human depth
  printf 'patient\tsample\tsample_id\thpv_type\thpv_reads\ttotal_reads\thpv_rpm\tcoverage_pct\thpv_depth\thuman_depth\thpv_copies_per_genome\tn_integrations\tqc_status\tother_viruses\n' > hpv_summary.tsv
  while IFS=, read -r S PT TISSUE CRAM; do
    total=$(awk -F'\t' '$1 == "SN" && $2 == "raw total sequences:" { print $3; exit }' \
            "$BATCH/reports/samtools/$S/$S.md.cram.stats" 2>/dev/null || true)
    depth=$(awk -F'\t' '$1 == "total" { print $4; exit }' "$BATCH/reports/mosdepth/$S/$S.md.mosdepth.summary.txt" 2>/dev/null || true)
    # ok = has a summary; novirus = finished, no virus >= 50 reads (reported as none); missing = no result (NA)
    if [ -s "samples/$S/$S.virusbreakend.vcf.summary.tsv" ]; then st=ok
    elif grep -qx "$S" no_virus.txt; then st=novirus; else st=missing; fi
    awk -F'\t' -v OFS='\t' -v s="$S" -v p="$PT" -v t="$TISSUE" -v total="${total:-NA}" -v hd="${depth:-NA}" -v st="$st" '
      NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
      $1 != s { next }
      { name = $(c["name_assigned"]); reads = $(c["numreads"]) + 0
        if ($(c["name_genus"]) ~ /papillomavirus/ || name ~ /[Pp]apillomavirus/) {
          if (reads > best) { best = reads; row = $0 }
        } else other = other (other ? ";" : "") name " (" reads ")" }
      END {
        if (st == "missing") { print p, t, s, "NA", "NA", total, "NA", "NA", "NA", hd, "NA", "NA", "NO_RESULT", ""; exit }
        if (best == "") { print p, t, s, "none", 0, total, (total + 0 > 0 ? 0 : "NA"), 0, 0, hd, 0, 0,
                                (st == "novirus") ? "NO_VIRUS" : "", other; exit }
        n = split(row, r, "\t")
        rpm = (total + 0 > 0) ? sprintf("%.3f", best / total * 1e6) : "NA"
        cp = (hd + 0 > 0) ? sprintf("%.2f", r[c["meandepth"]] / (hd / 2)) : "NA"   # viral copies per cell: human depth covers 2 copies (diploid), so depth/2 = 1 copy; not purity-adjusted
        print p, t, s, r[c["name_assigned"]], best, total, rpm, r[c["coverage"]], r[c["meandepth"]], hd, cp,
              r[c["integrations"]], r[c["QCStatus"]], other }' all_viruses.tsv >> hpv_summary.tsv
  done < samples.txt

  # integration breakpoints: virus-side position from the VCF record; human side from the paired breakend
  # (ALT like N[chr3:123[) or, for single breakends, the first host alignment in BEALN (chr:pos|strand|cigar|mapq)
  printf 'patient\tsample\tsample_id\tchrom\tpos\thpv_type\thpv_pos\tsupport\tqual\thost_mapq\tfilter\n' > hpv_integrations_all.tsv
  while IFS=, read -r S PT TISSUE CRAM; do
    v=samples/$S/$S.virusbreakend.vcf
    [ -s "$v" ] || continue
    # no summary = no virus table for this CRAM, so no integrations to read. The VCF virusbreakend leaves for
    # such a CRAM has a header bcftools can't parse ("Empty sample name"), which stopped the merge (2026-12-07)
    [ -s "samples/$S/$S.virusbreakend.vcf.summary.tsv" ] || continue
    hdr=$(gx bcftools view -h "$v")
    fmt='%CHROM\t%POS\t%ALT\t%QUAL\t%FILTER'
    for tag in BEALN VF BVF; do
      if grep -q "^##INFO=<ID=$tag," <<< "$hdr"; then fmt="$fmt\t%INFO/$tag"; else fmt="$fmt\t."; fi
    done
    gx bcftools query -f "$fmt\n" "$v" | awk -F'\t' -v OFS='\t' -v s="$S" -v p="$PT" -v t="$TISSUE" \
      -v sum="samples/$S/$S.virusbreakend.vcf.summary.tsv" '
      BEGIN { while ((getline l < sum) > 0) { split(l, f, "\t")
                if (!h) { for (i = 1; i in f; i++) c[f[i]] = i; h = 1; continue }
                rn = ("rname" in c) ? c["rname"] : c["#rname"]   # the summary names it rname (2.13.2)
                type[f[rn]] = f[c["name_assigned"]]; last = f[c["name_assigned"]] } }
      !($1 in type) && $1 ~ /^chr/ { next }   # human-side record of a paired call: the virus-side record is kept
      { chrom = "NA"; pos = "NA"; mq = "NA"
        x = $3; gsub(/\[/, "|", x); gsub(/\]/, "|", x); nq = split(x, q, "|"); partner = ""
        for (i = 2; i < nq; i++) if (q[i] ~ /:[0-9]+$/) partner = q[i]
        if (partner != "") { k = split(partner, a, ":"); pos = a[k]; chrom = substr(partner, 1, length(partner) - length(pos) - 1) }
        if ($6 != "." && $6 != "") {   # BEALN: first (best) host alignment of the assembled breakend sequence
          split($6, b, ","); split(b[1], e, "|"); mq = (e[4] != "") ? e[4] : "NA"
          if (partner == "") { split(e[1], a, ":"); chrom = a[1]; pos = a[2] } }
        # VIRUSBreakend integrations are breakend calls: VF (breakpoint support) is 0 and BVF holds the fragment
        # count (seen 2026-12-07 in one tumor: VF=0, BVF=84 on the PASS call). Use whichever is larger.
        vf = ($7 ~ /^[0-9]+$/) ? $7 + 0 : 0; bvf = ($8 ~ /^[0-9]+$/) ? $8 + 0 : 0
        sup = (vf > bvf) ? vf : bvf
        print p, t, s, chrom, pos, (($1 in type) ? type[$1] : last), $2, sup, $4, mq, $5 }' >> hpv_integrations_all.tsv
  done < samples.txt
  # hpv_integrations.tsv: calls with >= INT_MIN_SUPPORT fragments and host MAPQ >= INT_MIN_MAPQ, any FILTER
  # (FILTER kept as a column). Every virus is kept here; figures select the papillomavirus rows
  awk -F'\t' -v ms="$INT_MIN_SUPPORT" -v mq="$INT_MIN_MAPQ" \
    'NR == 1 || ($8 >= ms + 0 && $10 ~ /^[0-9]+$/ && $10 >= mq + 0)' hpv_integrations_all.tsv > hpv_integrations.tsv
  # n_integrations = HPV calls in hpv_integrations.tsv; n_integrations_all = every HPV call (VIRUSBreakend's own
  # count, the summary's integrations column, also includes other viruses' calls)
  awk -F'\t' -v OFS='\t' -v ms="$INT_MIN_SUPPORT" -v mq="$INT_MIN_MAPQ" '
    FILENAME == ARGV[1] { if (FNR > 1 && $6 ~ /[Pp]apilloma/) { all[$3]++
                            if ($8 >= ms + 0 && $10 ~ /^[0-9]+$/ && $10 >= mq + 0) pass[$3]++ }; next }
    FNR == 1 { for (i = 1; i <= NF; i++) if ($i == "n_integrations") c = i; print $0, "n_integrations_all"; next }
    $c == "NA" { print $0, "NA"; next }   # no result for this CRAM
    { $c = pass[$3] + 0; print $0, all[$3] + 0 }' hpv_integrations_all.tsv hpv_summary.tsv > hpv_summary.tmp \
    && mv hpv_summary.tmp hpv_summary.tsv

  echo "=== HPV per CRAM"; column -t -s $'\t' hpv_summary.tsv | cut -c1-200
  echo; echo "integrations: $(($(wc -l < hpv_integrations.tsv) - 1)) with >= $INT_MIN_SUPPORT fragments and host MAPQ >= $INT_MIN_MAPQ, of $(($(wc -l < hpv_integrations_all.tsv) - 1)) calls (all viruses)"
  sacct -j "$(tr ' ' ',' < logs/jobs.txt | tr ':' ',')" --format=JobID%20,State,Elapsed,MaxRSS,ExitCode > logs/sacct.txt 2>/dev/null || true
  echo "tables: $OUT/hpv_summary.tsv, $OUT/hpv_integrations.tsv, $OUT/all_viruses.tsv"
  ;;

*) echo "unknown STEP=$STEP (setup|vb|merge)"; exit 1 ;;
esac
