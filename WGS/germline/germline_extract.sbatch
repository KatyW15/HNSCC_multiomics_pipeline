#!/bin/bash
# Germline candidates for the WGS report's germline table (wgs_report/report_spec.md, section 3), extracted on Alpine
# so the table itself can be built locally. Works on sarek's published Strelka2 germline calls on the normals; sarek
# is not rerun. Minutes per sample.
#
#   sbatch germline_extract.sbatch                      # batch1_final (default)
#   sbatch --export=ALL,BATCH=/scratch/alpine/$USER/HNSCC_analysis/1_WGS/<batch> germline_extract.sbatch
#   sbatch --export=ALL,PATIENTS=<p1>:<p2> germline_extract.sbatch    # subset (':'-separated)
#
# Per normal sample:
#   1. Strelka2 germline variants (VEP-annotated by sarek: annotation/strelka/<normal>/*variants*VEP*.vcf.gz), PASS,
#      genotype with an ALT allele, split multiallelics + left-align (bcftools norm).
#   2. ClinVar annotation (INFO/CLNSIG, CLNREVSTAT, CLNDN) from the ClinVar VCF installed by Alpine_setup_postSarek
#      (clinvar module).
#   3. Keep a variant if VEP calls it protein-altering or splice (stop_gained, frameshift, splice donor/acceptor/region,
#      start/stop lost, missense, in-frame indel, protein_altering) OR ClinVar calls it (likely) pathogenic. VEP ran
#      with --filter_common, so common variants are already gone. Panel and gnomAD filtering happen locally.
#   4. Tumor read counts at the kept sites (bcftools mpileup of the tumor CRAM, MAPQ >= 20, BQ >= 20): the tumor VAF
#      for the "second hit" column (LOH or a second mutation in the tumor).
# Output in $OUT (default: germline/ inside the sarek output folder), and the whole folder as
# /scratch/alpine/$USER/transfer/<batch>_germline_candidates.tgz for download:
#   <normal>.germline_candidates.vcf.gz (+ .tbi)   step 1-3
#   <patient>.tumor_ad.tsv                         step 4: chrom, pos, ref, alt(s), tumor AD (ref,alt,...), tumor depth
#   germline_extract_summary.tsv                   counts per sample
#
# GERMLINE DATA ARE IDENTIFYING. Check IRB/consent terms for germline findings and return of results before sharing.
# Keep the bundle in private institutional storage only: never in the GitHub repository or a shared page.
#
# Needs: the clinvar setup module (Alpine_setup_postSarek), the sarek work dir (reference FASTA for the CRAMs).
# Optional overrides: OUT= WORK= REF= PATIENTS= TUMOR_AD=0 (skip step 4) TRANSFER=
#SBATCH --job-name=germline_extract
#SBATCH --partition=acpu
#SBATCH --account=amc-general
#SBATCH --qos=cpu-normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=08:00:00
#SBATCH --output=germline_extract_%j.log
set -euo pipefail

BATCH=${BATCH:-/scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch1_final}
NAME=$(basename "$BATCH")
OUT=${OUT:-$BATCH/germline}
WORK=${WORK:-/scratch/alpine/$USER/sarek_nextflow/$NAME/work}
TRANSFER=${TRANSFER:-/scratch/alpine/$USER/transfer}
TUMOR_AD=${TUMOR_AD:-1}
PATIENTS=${PATIENTS:-}; PATIENTS=${PATIENTS//:/,}
SHEET=$BATCH/csv/recalibrated.csv   # patient,sex,status,sample,cram,crai
JOBS=${SLURM_CPUS_PER_TASK:-1}

script_dir() {  # under sbatch the script runs from a spool copy, so ask Slurm for the submitted path
  if [ -n "${SLURM_JOB_ID:-}" ] && command -v scontrol >/dev/null 2>&1; then
    local cmd; cmd=$(scontrol show job "$SLURM_JOB_ID" 2>/dev/null | sed -n 's/^ *Command=//p' | head -1)
    if [ -n "$cmd" ] && [ -f "$cmd" ]; then dirname "$(readlink -f "$cmd")"; return; fi
  fi
  echo "${SLURM_SUBMIT_DIR:-$PWD}"
}
SRC=${SRC:-$(script_dir)}
HNSCC_ENV=${HNSCC_ENV:-$SRC/../Alpine_setup_postSarek/hnscc_env.sh}
[ -f "$HNSCC_ENV" ] || { echo "ERROR: $HNSCC_ENV not found (upload Alpine_setup_postSarek/ next to germline/, or set HNSCC_ENV=)"; exit 1; }
# shellcheck source=../Alpine_setup_postSarek/hnscc_env.sh
source "$HNSCC_ENV"
hnscc_require_setup clinvar
[ -s "$CLINVAR_VCF" ] || { echo "ERROR: ClinVar VCF not found: $CLINVAR_VCF"; exit 1; }
[ -s "$SHEET" ] || { echo "ERROR: $SHEET not found"; exit 1; }
bt() { hnscc_bcftools "$@"; }
# bcftools 1.22 prints a debug line ("pass=0 [...]") to stderr for every record a ~ (regex) filter tests; drop those
# lines and keep everything else bcftools reports
bt_re() { bt "$@" 2> >(grep -v '^pass=[01] ' >&2 || true); }

# reference the CRAMs were written with: the one post_sarek_qc linked, else a sarek task dir with fasta + fai
REF=${REF:-}
if [ -z "$REF" ] && [ -s "$BATCH/qc/ref/Homo_sapiens_assembly38.fasta.fai" ]; then REF=$BATCH/qc/ref/Homo_sapiens_assembly38.fasta; fi
if [ -z "$REF" ]; then
  while read -r fai; do REF=${fai%.fai}; [ -e "$REF" ] && break; REF=; done \
    < <(find "$WORK" -mindepth 3 -maxdepth 3 -name Homo_sapiens_assembly38.fasta.fai 2>/dev/null)
fi
[ -n "$REF" ] || { echo "ERROR: no reference FASTA (+ .fai) found in $BATCH/qc/ref or $WORK; set REF="; exit 1; }
REF=$(readlink -f "$REF")
HNSCC_BINDS+=(-B "$(dirname "$REF")")

mkdir -p "$OUT/scripts" "$TRANSFER"
cp "$SRC/germline_extract.sbatch" "$OUT/scripts/" 2>/dev/null || true
cd "$OUT"
echo "batch: $BATCH"; echo "output: $OUT"; echo "reference: $REF"
echo "ClinVar: $CLINVAR_VCF ($(cat "$CLINVAR_DIR/version.txt" 2>/dev/null || echo 'version unknown'))"
bt --version | head -1

# patient, normal sample, normal CRAM, tumor CRAM (status from sarek's own sheet: 1 = tumor)
awk -F, -v keep="$PATIENTS" '
  BEGIN { n = split(keep, k, ","); for (i = 1; i <= n; i++) want[k[i]] = 1 }
  NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
  n == 0 || ($c["patient"] in want) {
    if ($c["status"] == 1) t[$c["patient"]] = $c["cram"]; else { nm[$c["patient"]] = $c["sample"]; nc[$c["patient"]] = $c["cram"] } }
  END { for (p in nm) print p "\t" nm[p] "\t" nc[p] "\t" ((p in t) ? t[p] : "") }' "$SHEET" | sort > samples.tsv
[ -s samples.tsv ] || { echo "ERROR: no normals selected (PATIENTS=$PATIENTS)"; exit 1; }
echo "$(wc -l < samples.tsv) normals, $JOBS at a time"

# bcftools reads "|" inside a quoted pattern literally (it is not "or"), so every consequence gets its own term
CONSEQ=(stop_gained frameshift_variant splice_acceptor_variant splice_donor_variant splice_region_variant start_lost
        stop_lost missense_variant inframe_insertion inframe_deletion protein_altering_variant)
KEEP=$(printf 'INFO/CSQ~"%s" || ' "${CONSEQ[@]}")'INFO/CLNSIG~"athogenic"'

one() {  # one <patient> <normal> <tumor cram>
  local P=$1 N=$2 TC=$3 IN
  # sarek writes several VEP-annotated files per normal; the germline call set is <normal>.strelka.variants_VEP.ann.vcf.gz
  # (not the genome/gVCF one). Take that exact name, else the only "variants" file that is not a genome file.
  IN=$BATCH/annotation/strelka/$N/$N.strelka.variants_VEP.ann.vcf.gz
  if [ ! -s "$IN" ]; then
    local cands
    cands=$(ls "$BATCH"/annotation/strelka/"$N"/*.vcf.gz 2>/dev/null | grep -i 'variants' | grep -vi 'genome' || true)
    if [ "$(printf '%s\n' "$cands" | grep -c .)" != 1 ]; then
      echo "$P: cannot pick the germline VCF in $BATCH/annotation/strelka/$N/ (set the name in the script); files there:"
      ls "$BATCH"/annotation/strelka/"$N"/ | sed 's/^/    /'; return 1
    fi
    IN=$cands
  fi
  echo "$P: input $(basename "$IN")"
  if [ ! -s "$N.germline_candidates.vcf.gz.tbi" ]; then
    # annotate -a <VCF> walks both files by position, so its input must be an indexed file, not a stream
    bt view -f PASS -i 'GT="alt"' "$IN" -Ou | bt norm -m -any -f "$REF" -Oz -o "$N.norm.tmp.vcf.gz"
    bt index -f -t "$N.norm.tmp.vcf.gz"
    bt annotate -a "$CLINVAR_VCF" -c INFO/CLNSIG,INFO/CLNREVSTAT,INFO/CLNDN "$N.norm.tmp.vcf.gz" -Ou \
      | bt_re view -i "$KEEP" -Oz -o "$N.germline_candidates.tmp.vcf.gz"
    rm -f "$N.norm.tmp.vcf.gz" "$N.norm.tmp.vcf.gz.tbi"
    mv "$N.germline_candidates.tmp.vcf.gz" "$N.germline_candidates.vcf.gz"
    bt index -f -t "$N.germline_candidates.vcf.gz"
  fi
  local n_all n_plp
  n_all=$(bt view -H "$N.germline_candidates.vcf.gz" | wc -l)
  n_plp=$(bt_re view -H -i 'INFO/CLNSIG~"athogenic" && INFO/CLNSIG!~"onflicting"' "$N.germline_candidates.vcf.gz" | wc -l)
  local n_t="skipped"
  if [ "$TUMOR_AD" = 1 ] && [ -n "$TC" ]; then
    if [ ! -s "$P.tumor_ad.tsv" ]; then
      bt query -f '%CHROM\t%POS\n' "$N.germline_candidates.vcf.gz" | sort -u -k1,1 -k2,2n > "$P.sites.tsv"
      { printf 'chrom\tpos\tref\talts\ttumor_ad\ttumor_depth\n'
        bt mpileup -f "$REF" -R "$P.sites.tsv" -a FORMAT/AD,FORMAT/DP -q 20 -Q 20 -d 1000 "$TC" -Ou 2>/dev/null \
          | bt query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD\t%DP]\n'
      } > "$P.tumor_ad.tsv.tmp" && mv "$P.tumor_ad.tsv.tmp" "$P.tumor_ad.tsv"
      rm -f "$P.sites.tsv"
    fi
    n_t=$(($(wc -l < "$P.tumor_ad.tsv") - 1))
  fi
  printf '%s\t%s\t%s\t%s\t%s\n' "$P" "$N" "$n_all" "$n_plp" "$n_t" > "$P.summary.part"
  echo "$P: $n_all candidates ($n_plp ClinVar P/LP), tumor sites: $n_t"
}

fails=0
while IFS=$'\t' read -r P N NC TC; do
  while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do wait -n 2>/dev/null || wait; done
  # not "( ... ) || ...": bash ignores set -e inside a command whose status is tested, so a failing step would go
  # unnoticed; an ERR trap with set -eE marks the failure instead (and stops that sample)
  ( set -eE; trap 'echo "  FAILED $P"; touch "$P.failed"; rm -f "$N".*.tmp.vcf.gz* "$P.tumor_ad.tsv.tmp"; exit 1' ERR
    one "$P" "$N" "$TC" ) &
done < samples.tsv
wait
# nullglob + array: "ls ./*.failed | wc -l" exits non-zero when nothing failed, which set -euo pipefail
# then treats as an error - i.e. the run died exactly when every sample had worked (seen 2026-12-18)
shopt -s nullglob; failed_files=(./*.failed); fails=${#failed_files[@]}
if [ "$fails" -gt 0 ]; then rm -f "${failed_files[@]}"; fi

{ printf 'patient\tnormal\tcandidates\tclinvar_plp\ttumor_sites\n'; cat ./*.summary.part 2>/dev/null | sort; } > germline_extract_summary.tsv
rm -f ./*.summary.part
echo; column -t germline_extract_summary.tsv
echo "samples with output: $(($(wc -l < germline_extract_summary.tsv) - 1)) / $(wc -l < samples.tsv); failed: $fails"

tar czf "$TRANSFER/${NAME}_germline_candidates.tgz" -C "$(dirname "$OUT")" "$(basename "$OUT")"
echo "download: $TRANSFER/${NAME}_germline_candidates.tgz ($(du -h "$TRANSFER/${NAME}_germline_candidates.tgz" | cut -f1))"
echo "REMINDER: germline data are identifying; keep the download in private institutional storage only."
