#!/bin/bash
# Why are there no TP53 mutations in the consensus calls? (batch1_tnfix: 0 of 30 tumors; ~85% of HPV- HNSCC
# carry one.) The normals are adjacent tissue, so the leading suspect is tumor / field-cancerized cells in the
# normal: a TP53 mutation present in both samples is rejected by Mutect2 (normal_artifact) and Strelka2.
# Works on sarek's published VCFs and CRAMs; sarek is not rerun. Minutes in total.
#
#   sbatch --export=ALL,BATCH=/scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch1_tnfix,WORK=/scratch/alpine/$USER/sarek_nextflow/test/work tp53_check.sbatch
#   sbatch tp53_check.sbatch                                     # needs BATCH (export BATCH=<sarek outdir> first)
# Reads-only mode (automatic when the batch has no variant_calling/mutect2 yet, e.g. batch1_final mid-run): pairs
# come from the sheet (patient, status 1 = tumor) and only step 3 runs, on the CRAMs the sheet lists (the
# markduplicates CRAMs if that is the latest stage). That already answers whether TP53 mutations are in the reads
# and whether the normal carries them too.
#   ... ,PAIRS=<tumor>_vs_<normal>[,...]                         # quick test on a subset
#
# Per pair (tumor/normal as sarek ran them, from the <tumor>_vs_<normal> folder names):
#   1. Mutect2: every record in TP53 (chr17:7,661,779-7,687,546), any FILTER, with VEP's protein change
#      (annotation/mutect2/<pair>/<pair>.mutect2.filtered_VEP.ann.vcf.gz; unannotated filtered VCF as fallback)
#   2. Strelka2: every somatic SNV/indel record in TP53, any FILTER, with tier-1 read counts
#   3. bcftools mpileup of the tumor and normal CRAMs over TP53: read counts at every position, independent of
#      either caller, and coverage of the 1,182 bp coding sequence. Three settings, to see which filter costs reads:
#        strict      bcftools defaults + MAPQ >= 20, BQ >= 20 (drops read pairs not flagged "properly paired")
#        orphans     strict + -A (keeps improperly paired reads; chimeric libraries have many)
#        permissive  -A -B (no BAQ), MAPQ >= 20 (as Mutect2), BQ >= 13; mutation candidates come from this one
#      Duplicates, secondary, QC-fail and unmapped reads are excluded in all three.
#      (2026-12-04, batch1_final reads-only: strict gave 0.3-4x over TP53 where Mutect2 sees 20-60x.)
#   4. tumor DNA in the normal, genome-wide: alt reads in the normal at Mutect2's confident tumor SNVs (tin_ratio
#      ~ tumor-cell fraction in the normal / purity; ~0 for a clean normal)
#
# Output in $OUT (default: tp53_check/ inside the sarek output folder):
#   <batch>_tp53_summary.tsv   one row per pair: verdict, Mutect2/Strelka2 coding calls with FILTER and read
#                              counts, read-level candidates, TP53 coverage, genome-wide tumor-in-normal stats
#   <batch>_tp53_callers.tsv   every Mutect2/Strelka2 record in TP53
#   <batch>_tp53_pileup.tsv    every TP53 position with >= 3 alt reads and >= 5% VAF in tumor or normal
#   <batch>_tp53_low_support.tsv  TP53 coding/splice mutations outside the consensus with >= 2 tumor alt reads and
#                              none in the normal (not germline P72R); wgs_figures.R / oncokb_post.R lowsupport=
#   <pair>/                    raw extracts; scripts/
# and /scratch/alpine/$USER/transfer/<batch>_tp53_check.tgz for download (tables only, no reads).
# Verdicts: "Mutect2 filtered: normal_artifact" = the mutation is there but was rejected because the normal has it
# too; "in reads, no Mutect2 record" = neither caller emitted it; "no TP53 coding mutation in reads" = really absent.
# Optional overrides: OUT= WORK= PAIRS= REF= SHEET= BCFTOOLS= (path to a local bcftools instead of sarek's)
#SBATCH --job-name=tp53_check
#SBATCH --partition=acpu
#SBATCH --account=amc-general
#SBATCH --qos=cpu-normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=tp53_check_%j.log
set -euo pipefail

BATCH=${BATCH:?set BATCH= to the sarek output folder of the batch, e.g. /scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2}
NAME=$(basename "$BATCH")
OUT=${OUT:-$BATCH/tp53_check}
WORK=${WORK:-/scratch/alpine/$USER/sarek_nextflow/$(basename "$BATCH")/work}   # the batch's Nextflow work dir
TRANSFER=${TRANSFER:-/scratch/alpine/$USER/transfer}
# sheet with each sample's CRAM: sarek's csv/recalibrated.csv, or for a run started at --step variant_calling
# (e.g. batch1_tnfix) the input sheet the run script kept in the output folder (<batch>_variant_calling.csv)
SHEET=${SHEET:-}
if [ -z "$SHEET" ]; then
  for f in "$BATCH/csv/recalibrated.csv" "$BATCH"/*variant_calling*.csv "$BATCH/csv/markduplicates.csv" \
           "$BATCH/csv/markduplicates_no_table.csv"; do [ -s "$f" ] && { SHEET=$f; break; }; done
fi
JOBS=${SLURM_CPUS_PER_TASK:-1}
GENE=chr17:7661779-7687546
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
[ -f "$SRC/tp53_check.py" ] || { echo "ERROR: $SRC/tp53_check.py not found (set SRC=)."; exit 1; }
[ -n "$SHEET" ] && [ -s "$SHEET" ] || { echo "ERROR: no sample sheet with CRAM paths in $BATCH (csv/recalibrated.csv, csv/markduplicates*.csv or *variant_calling*.csv); set SHEET="; exit 1; }
command -v python3 >/dev/null || { echo "ERROR: python3 not found"; exit 1; }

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
  if [ -z "$BCF_IMG" ]; then   # batch has not run bcftools yet: any bcftools image Nextflow cached, else pull one
    BCF_IMG=$(find "/scratch/alpine/$USER" "/scratch/alpine/$USER/singularity" -maxdepth 2 -name '*bcftools*.img' 2>/dev/null | sort | tail -1)
  fi
  if [ -z "$BCF_IMG" ]; then
    BCF_IMG=/scratch/alpine/$USER/singularity/bcftools_1.20.sif
    mkdir -p "$(dirname "$BCF_IMG")"
    [ -s "$BCF_IMG" ] || singularity pull "$BCF_IMG" https://depot.galaxyproject.org/singularity/bcftools:1.20--h8b25389_0
  fi
  [ -s "$BCF_IMG" ] || { echo "no bcftools container (set BCFTOOLS= to a bcftools binary)"; exit 1; }
  echo "bcftools container: $BCF_IMG"
  bt() { singularity exec "${BINDS[@]}" "$BCF_IMG" bcftools "$@"; }
fi

# reference the CRAMs were written with: the one post_sarek_qc linked, else a sarek task dir with fasta + fai
REF=${REF:-}
if [ -z "$REF" ] && [ -s "$BATCH/qc/ref/Homo_sapiens_assembly38.fasta.fai" ]; then
  REF=$BATCH/qc/ref/Homo_sapiens_assembly38.fasta
fi
if [ -z "$REF" ]; then
  while read -r fai; do REF=${fai%.fai}; [ -e "$REF" ] && break; REF=; done \
    < <(find "$WORK" -mindepth 3 -maxdepth 3 -name Homo_sapiens_assembly38.fasta.fai)
fi
[ -n "$REF" ] || { echo "no staged fasta+fai found in $WORK (or set REF=)"; exit 1; }

mkdir -p "$OUT/scripts" "$TRANSFER"
cp "$SRC/tp53_check.sbatch" "$SRC/tp53_check.py" "$OUT/scripts/"
cd "$OUT"
echo "batch: $BATCH"; echo "output: $OUT"; echo "reference: $(readlink -f "$REF")"
bt --version | head -1

# pair, tumor sample, normal sample, tumor CRAM, normal CRAM (tumor/normal as sarek ran them; the sheet is used
# only to find each sample's CRAM, by the sample and cram columns)
cram_of() { awk -F, -v s="$1" 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next } $c["sample"] == s { print $c["cram"] }' "$SHEET"; }
head -1 "$SHEET" | tr ',' '\n' | grep -qx cram || { echo "ERROR: $SHEET has no cram column"; exit 1; }
echo "sample sheet: $SHEET"
: > pairs_crams.tsv
if [ -d "$BATCH/variant_calling/mutect2" ]; then
  MODE=full
  for d in "$BATCH"/variant_calling/mutect2/*_vs_*/; do
    P=$(basename "$d"); T=${P%%_vs_*}; N=${P#*_vs_}
    printf '%s\t%s\t%s\n' "$P" "$T" "$N"
  done
else
  # no variant calls yet: tumor/normal from the sheet's status column (sarek's own sheet for this batch)
  MODE=reads-only
  awk -F, 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
           { if ($c["status"] == 1) t[$c["patient"]] = $c["sample"]; else n[$c["patient"]] = $c["sample"] }
           END { for (p in t) if (p in n) print t[p] "_vs_" n[p] "\t" t[p] "\t" n[p] }' "$SHEET" | sort
fi > pairs_found.tsv
echo "mode: $MODE"
while IFS=$'\t' read -r P T N; do
  if [ -n "${PAIRS:-}" ] && [[ ",$PAIRS," != *",$P,"* ]]; then continue; fi
  TC=$(cram_of "$T"); NC=$(cram_of "$N")
  if [ -z "$TC" ] || [ -z "$NC" ]; then echo "$P: CRAM not in $SHEET, skipped"; continue; fi
  if [ ! -s "$TC" ] || [ ! -s "$NC" ]; then echo "$P: CRAM not on disk yet ($( [ -s "$TC" ] && echo "$NC" || echo "$TC")), skipped"; continue; fi
  printf '%s\t%s\t%s\t%s\t%s\n' "$P" "$T" "$N" "$TC" "$NC" >> pairs_crams.tsv
done < pairs_found.tsv
NP=$(wc -l < pairs_crams.tsv)
[ "$NP" -gt 0 ] || { echo "no pairs found ($MODE mode; PAIRS=${PAIRS:-})"; exit 1; }
cut -f1-3 pairs_crams.tsv > pairs.tsv
echo "$NP pairs, $JOBS at a time"

one_pair() {  # one_pair <pair> <tumor> <normal> <tumor cram> <normal cram>
  local P=$1 T=$2 N=$3 TC=$4 NC=$5 M2 M2CSQ=1 SS SI
  mkdir -p "$P"
  M2=$BATCH/annotation/mutect2/$P/$P.mutect2.filtered_VEP.ann.vcf.gz
  if [ ! -s "$M2" ]; then M2=$BATCH/variant_calling/mutect2/$P/$P.mutect2.filtered.vcf.gz; M2CSQ=0; fi
  SS=$BATCH/variant_calling/strelka/$P/$P.strelka.somatic_snvs.vcf.gz
  SI=$BATCH/variant_calling/strelka/$P/$P.strelka.somatic_indels.vcf.gz
  # 1. Mutect2 in TP53 (index if there is one, else stream)
  if [ "$MODE" = reads-only ]; then
    :
  elif [ -s "$M2" ]; then
    bt view -h "$M2" > "$P/m2_header.txt"
    grep '^##INFO=<ID=CSQ' "$P/m2_header.txt" > "$P/m2_csq_header.txt" || true
    # sample names inside the VCF (sarek writes <patient>_<sample>), from Mutect2's own header
    local TS NS
    TS=$(awk -F= '/^##tumor_sample=/ { print $2; exit }' "$P/m2_header.txt")
    NS=$(awk -F= '/^##normal_sample=/ { print $2; exit }' "$P/m2_header.txt")
    rm -f "$P/m2_header.txt"
    if [ -z "$TS" ] || [ -z "$NS" ]; then echo "$P: no ##tumor_sample/##normal_sample in $M2"; TS=$T; NS=$N; fi
    printf '%s\t%s\n' "$TS" "$NS" > "$P/m2_samples.tsv"
    local loc=(-r "$GENE"); [ -s "$M2.tbi" ] || [ -s "$M2.csi" ] || loc=(-t "$GENE")
    if [ "$M2CSQ" = 1 ]; then
      bt query "${loc[@]}" -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%INFO/CSQ[\t%SAMPLE=%AD]\n' "$M2" > "$P/m2_tp53.tsv"
    else
      bt query "${loc[@]}" -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t.[\t%SAMPLE=%AD]\n' "$M2" > "$P/m2_tp53.tsv"
    fi
    # 4. genome-wide tumor-in-normal from Mutect2's SNV records
    bt query -i 'TYPE="snp"' -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER[\t%SAMPLE=%AD]\n' "$M2" \
      | python3 "$SRC/tp53_check.py" tin --tumor "$TS" --normal "$NS" > "$P/tin.tsv"
  else
    echo "$P: no Mutect2 VCF"
  fi
  # 2. Strelka2 in TP53
  if [ "$MODE" = reads-only ]; then
    :
  elif [ -s "$SS" ] && [ -s "$SI" ]; then
    {
      bt query -t "$GENE" -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER[\t%SAMPLE=%AU;%CU;%GU;%TU]\n' "$SS"
      bt query -t "$GENE" -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER[\t%SAMPLE=%TAR;%TIR]\n' "$SI"
    } > "$P/strelka_tp53.tsv"
  else
    echo "$P: no Strelka2 VCFs"
  fi
  # 3. pileup of both CRAMs over TP53 (every covered position; tumor first)
  local set name opts
  for set in "strict|-q 20 -Q 20" "orphans|-A -q 20 -Q 20" "permissive|-A -B -q 20 -Q 13"; do
    name=${set%%|*}; opts=${set#*|}
    # shellcheck disable=SC2086
    bt mpileup -f "$REF" -r "$GENE" -a FORMAT/AD $opts -d 2000 "$TC" "$NC" -Ou 2>/dev/null \
      | bt query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > "$P/pileup_tp53.$name.tsv.tmp"
    mv "$P/pileup_tp53.$name.tsv.tmp" "$P/pileup_tp53.$name.tsv"
  done
  cp "$P/pileup_tp53.permissive.tsv" "$P/pileup_tp53.tsv"
  local nm=0 ns=0
  [ -f "$P/m2_tp53.tsv" ] && nm=$(wc -l < "$P/m2_tp53.tsv")
  [ -f "$P/strelka_tp53.tsv" ] && ns=$(wc -l < "$P/strelka_tp53.tsv")
  echo "$P: Mutect2 $nm records, Strelka2 $ns, pileup $(wc -l < "$P/pileup_tp53.tsv") positions"
}
while IFS=$'\t' read -r P T N TC NC; do
  while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do wait -n 2>/dev/null || wait; done
  one_pair "$P" "$T" "$N" "$TC" "$NC" &
done < pairs_crams.tsv
wait

echo
python3 "$SRC/tp53_check.py" summary --pairs pairs.tsv --dir . --prefix "${NAME}_tp53"
echo
# low-support TP53 mutations (input for wgs_figures.R / oncokb_post.R lowsupport=); needs caller records, so full mode
python3 "$SRC/tp53_check.py" lowsupport --callers "${NAME}_tp53_callers.tsv" --pileup "${NAME}_tp53_pileup.tsv" \
  --out "${NAME}_tp53_low_support.tsv"
tar czf "$TRANSFER/${NAME}_tp53_check.tgz" -C "$(dirname "$OUT")" \
  "$(basename "$OUT")/${NAME}_tp53_summary.tsv" "$(basename "$OUT")/${NAME}_tp53_callers.tsv" \
  "$(basename "$OUT")/${NAME}_tp53_pileup.tsv" "$(basename "$OUT")/${NAME}_tp53_low_support.tsv" "$(basename "$OUT")/scripts"
echo "download: $TRANSFER/${NAME}_tp53_check.tgz"
