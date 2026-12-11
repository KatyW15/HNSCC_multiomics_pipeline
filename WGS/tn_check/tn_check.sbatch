#!/bin/bash
# Which sample of each pair is the tumor? Tumors show allelic imbalance (LOH, copy-number changes) at germline
# heterozygous SNPs; normal tissue stays near 50% alt reads everywhere. Independent of the tumor/normal labels.
# Works on sarek's recalibrated CRAMs; sarek is not rerun.
#
#   sbatch tn_check.sbatch                                         # needs BATCH (export BATCH=<sarek outdir> first)
#   PATIENTS=<patient1>,<patient2> sbatch tn_check.sbatch                # quick test on a subset
#
# Per patient: bcftools mpileup of both CRAMs at somalier's ~17k common SNP sites (MAPQ>=20, BQ>=20), autosomes.
# Sites heterozygous in the patient: >=10 reads in each sample and 20-80% alt reads in the two samples together.
# Per sample and 20 Mb window (>=20 such sites): mean |alt fraction - 0.5|. A balanced normal at ~22x gives ~0.085;
# a window counts as imbalanced above 0.15 (LOH at 60% purity gives ~0.3).
# Verdict: the sample with >=3 more imbalanced windows (and higher genome-wide imbalance) is the tumor.
#
# Output in $OUT (default: tn_check/ inside the sarek output folder):
#   <patient>.ad.tsv              chrom pos ref/alt reads for the labelled tumor, then the labelled normal
#   <patient>.windows.tsv         per 20 Mb window: sites, mean imbalance labelled tumor / labelled normal
#   <batch>_tn_check.tsv          one row per patient with the verdict
# Optional overrides: OUT= WORK= PATIENTS= REF= SITES= BCFTOOLS= (path to a local bcftools instead of sarek's)
#SBATCH --job-name=tn_check
#SBATCH --partition=acpu
#SBATCH --account=amc-general
#SBATCH --qos=cpu-normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=tn_check_%j.log
set -euo pipefail

BATCH=${BATCH:?set BATCH= to the sarek output folder of the batch, e.g. /scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2}
NAME=$(basename "$BATCH")
OUT=${OUT:-$BATCH/tn_check}
WORK=${WORK:-/scratch/alpine/$USER/sarek_nextflow/$(basename "$BATCH")/work}   # the batch's Nextflow work dir
SITES=${SITES:-/scratch/alpine/$USER/software/somalier/sites.hg38.vcf.gz}
SHEET=$BATCH/csv/recalibrated.csv   # patient,sex,status,sample,cram,crai
JOBS=${SLURM_CPUS_PER_TASK:-1}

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
  [ -n "$BCF_IMG" ] || { echo "bcftools container not found via $BATCH/pipeline_info"; exit 1; }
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
[ -s "$SITES" ] || { echo "somalier sites not found: $SITES (run post_sarek_qc first, or set SITES=)"; exit 1; }

mkdir -p "$OUT/scripts"
cp "$0" "$OUT/scripts/tn_check.sbatch" 2>/dev/null || true
cd "$OUT"
echo "batch: $BATCH"; echo "output: $OUT"; echo "reference: $(readlink -f "$REF")"; echo "sites: $SITES"
bt --version | head -1

# autosomal SNP sites as a regions file (mpileup jumps through the CRAM index to each one)
bt query -f '%CHROM\t%POS\n' "$SITES" | awk '$1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/' > sites.autosomes.tsv
echo "$(wc -l < sites.autosomes.tsv) autosomal sites"

# patient -> labelled tumor CRAM, labelled normal CRAM
tail -n +2 "$SHEET" | awk -F, -v keep="${PATIENTS:-}" '
  BEGIN { n = split(keep, k, ","); for (i = 1; i <= n; i++) want[k[i]] = 1 }
  n == 0 || ($1 in want) { if ($3 == 1) t[$1] = $5; else nm[$1] = $5 }
  END { for (p in t) if (p in nm) print p "\t" t[p] "\t" nm[p] }' | sort > pairs.tsv
N=$(wc -l < pairs.tsv)
[ "$N" -gt 0 ] || { echo "no patients selected (PATIENTS=${PATIENTS:-})"; exit 1; }
echo "$N patients, $JOBS at a time"

pileup() {  # pileup <patient> <labelled tumor cram> <labelled normal cram>: writes <patient>.ad.tsv
  local P=$1
  if [ -s "$P.ad.tsv" ]; then echo "$P: pileup already done"; return 0; fi
  bt mpileup -f "$REF" -R sites.autosomes.tsv -a FORMAT/AD -q 20 -Q 20 -d 500 "$2" "$3" -Ou 2>/dev/null \
    | bt query -f '%CHROM\t%POS\t%ALT[\t%AD]\n' \
    | awk -F'\t' -v OFS='\t' '{ split($4, t, ","); split($5, n, ",")
        alt = ($3 ~ /^</) ? 0 : 1   # first ALT is the most common non-reference allele, <*> if none
        print $1, $2, t[1] + 0, (alt ? t[2] + 0 : 0), n[1] + 0, (alt ? n[2] + 0 : 0) }' > "$P.ad.tsv.tmp"
  mv "$P.ad.tsv.tmp" "$P.ad.tsv"
  echo "$P: $(wc -l < "$P.ad.tsv") sites"
}
while IFS=$'\t' read -r P T NM; do
  while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do wait -n 2>/dev/null || wait; done
  pileup "$P" "$T" "$NM" &
done < pairs.tsv
wait

# per patient: het sites, per-window imbalance, verdict
{
  printf 'patient\thet_sites\timbalance_labelled_tumor\timbalance_labelled_normal\twindows\timbalanced_windows_labelled_tumor\timbalanced_windows_labelled_normal\tverdict\n'
  while IFS=$'\t' read -r P T NM; do
    [ -s "$P.ad.tsv" ] || { printf '%s\t0\tna\tna\t0\t0\t0\tno pileup\n' "$P"; continue; }
    awk -F'\t' -v OFS='\t' -v p="$P" -v win="$P.windows.tsv" '
      { dt = $3 + $4; dn = $5 + $6
        if (dt < 10 || dn < 10) next
        af = ($4 + $6) / (dt + dn); if (af < 0.2 || af > 0.8) next     # heterozygous in this person
        it = $4 / dt - 0.5; if (it < 0) it = -it
        in_ = $6 / dn - 0.5; if (in_ < 0) in_ = -in_
        w = $1 "\t" int($2 / 20000000) * 20; if (!(w in n)) order[++nw] = w
        n[w]++; st[w] += it; sn[w] += in_; h++; gt += it; gn += in_ }
      END {
        print "chrom\tstart_mb\tsites\timbalance_labelled_tumor\timbalance_labelled_normal" > win
        for (i = 1; i <= nw; i++) { w = order[i]
          printf "%s\t%d\t%.4f\t%.4f\n", w, n[w], st[w] / n[w], sn[w] / n[w] > win
          if (n[w] < 20) continue
          used++; if (st[w] / n[w] > 0.15) wt++; if (sn[w] / n[w] > 0.15) wn++ }
        mt = h ? gt / h : 0; mn = h ? gn / h : 0
        v = "unclear"
        if (wn >= wt + 3 && mn > mt) v = "SWAPPED: labelled normal is the tumor"
        if (wt >= wn + 3 && mt > mn) v = "as labelled"
        printf "%s\t%d\t%.4f\t%.4f\t%d\t%d\t%d\t%s\n", p, h, mt, mn, used, wt, wn, v }' "$P.ad.tsv"
  done < pairs.tsv
} > "${NAME}_tn_check.tsv"

column -t -s $'\t' "${NAME}_tn_check.tsv"
echo
echo "verdicts: $(tail -n +2 "${NAME}_tn_check.tsv" | cut -f8 | sort | uniq -c | tr -s ' \n' ' ')"
