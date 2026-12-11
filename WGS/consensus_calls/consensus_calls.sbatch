#!/bin/bash
# Somatic consensus calls for a tumor/normal WGS batch. Two modes, chosen automatically:
#   2 callers (no MuSE run found): SNVs/indels called PASS by BOTH Mutect2 and Strelka2.
#   3 callers (MuSE output found in $BATCH, or in a separate ${BATCH}_muse run):
#     SNVs   >= 2 of {Mutect2 PASS, Strelka2 PASS, MuSE}  (MC3/PCAWG-style vote)
#     indels Mutect2 PASS AND Strelka2 PASS, as before (MuSE calls SNVs only)
#     A Mutect2 record that Mutect2 itself filtered (e.g. normal_artifact, weak_evidence) is RESCUED when Strelka2
#     and MuSE both called it, unless one of its filters is in RESCUE_BLOCK (default panel_of_normals,germline,orientation:
#     known artefact sites, likely germline variants and read-orientation (8-oxoG/FFPE) damage, which Strelka2/MuSE do not screen for). Rescued records
#     get FILTER=PASS and INFO/M2_FILTER = Mutect2's original filters.
#     Strelka2+MuSE SNVs that Mutect2 never emitted at all have no Mutect2 record (no AD/AF in Mutect2's format),
#     so they go to a separate <pair>.consensus_no_mutect2.vcf.gz (MuSE records, VEP-annotated) and are counted
#     in the summary; they are NOT in <pair>.consensus.vcf.gz, which figure_inputs/TMB/OncoKB read.
# Works on sarek's published VCFs; sarek is not rerun. One job, pairs run one after another (bcftools only,
# a few minutes per pair; longer with MuSE because every Mutect2 record, PASS or not, is matched).
#
#   sbatch consensus_calls.sbatch                                  # needs BATCH (export BATCH=<sarek outdir> first)
#   BATCH=/scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2 sbatch consensus_calls.sbatch
#   PAIRS=<patient>_tumor_wgs_vs_<patient>_normal_wgs sbatch consensus_calls.sbatch   # quick test on a subset
#   FORCE=1 sbatch consensus_calls.sbatch                          # redo pairs that already have output
#
# Per pair:
#   1. PASS records only; split multiallelics and left-align against the reference (bcftools norm), so both
#      callers describe the same indel the same way
#   2. matching is done on atomized copies: Mutect2 reports adjacent substitutions as one MNV (e.g. CC>AA, the
#      tobacco doublet), Strelka2 as separate SNVs. A Mutect2 record is in the consensus only if ALL of its atoms
#      were also called by Strelka2 (same position, REF and ALT)
#   3. the consensus VCF holds the original Mutect2 records, so VEP's CSQ and the tumor/normal AD/AF stay intact
#      (MNVs stay MNVs)
#
# Output in $OUT (default: consensus/ inside the sarek output folder):
#   <pair>/<pair>.consensus.vcf.gz      consensus calls (Mutect2 records + VEP CSQ); input for TMB, vcf2maf, OncoKB
#   <pair>/<pair>.consensus_no_mutect2.vcf.gz   3 callers only: Strelka2+MuSE SNVs absent from Mutect2's VCF
#   <pair>/<pair>.calls.tsv             every call from any caller with its support (both/mutect2/strelka; muse
#                                       when neither Mutect2 PASS nor Strelka2 called it) and tumor VAF, for
#                                       caller-overlap and VAF plots. 3 callers adds: callers (e.g.
#                                       mutect2+strelka+muse), consensus (1/0), mutect2_filter (Mutect2's FILTER,
#                                       "absent" if Mutect2 has no record there)
#   <batch>_consensus_summary.tsv       one row per pair: Mutect2 PASS, consensus by type, caller-only counts,
#                                       SNV/indel concordance (Mutect2 PASS & Strelka2 / either: same definition in
#                                       both modes, so tnfix and batch1_final stay comparable); 3 callers adds
#                                       rescued, consensus_no_mutect2, muse_snv
#   <batch>_calls.tsv.gz                all pairs' calls.tsv in one table
#   <pair>/.mode, scripts/ (copy used for this run)
# Optional overrides: OUT= WORK= PAIRS= FORCE=1 BCFTOOLS= (path to a local bcftools instead of sarek's container)
#   MUSE=auto|1|0 (default auto: use MuSE if $MUSE_BATCH/variant_calling/muse exists; 1 = required)
#   MUSE_BATCH= (default: $BATCH if it has variant_calling/muse, else ${BATCH}_muse)  MUSE_FILTER=all|PASS (default all: MuSE's README says keep PASS and
#   Tier1-5 for WGS)  RESCUE_BLOCK=panel_of_normals,germline,orientation (comma list; empty = rescue regardless of
#   filter). orientation added 2026-12-10: in one batch1_final tumor, 12,661 rescues were almost all orientation-filtered
#   G>T/C>A (8-oxoG damage) that Strelka2 and MuSE both call; Mutect2's read-orientation model is the only caller that
#   catches it. A changed list changes the mode, so every pair is redone on the next run.
# A pair whose output was made in the other mode is redone automatically (no FORCE needed).
#SBATCH --job-name=consensus
#SBATCH --partition=acpu
#SBATCH --account=amc-general
#SBATCH --qos=cpu-normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --output=consensus_calls_%j.log
set -euo pipefail

BATCH=${BATCH:?set BATCH= to the sarek output folder of the batch, e.g. /scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2}
NAME=$(basename "$BATCH")
OUT=${OUT:-$BATCH/consensus}
WORK=${WORK:-/scratch/alpine/$USER/sarek_nextflow/$(basename "$BATCH")/work}   # the batch's Nextflow work dir
# MuSE output: in the batch itself (sarek/run_sarek.sh runs MuSE in the main run), else a separate <batch>_muse run
# (how batch1_final was done)
if [ -z "${MUSE_BATCH:-}" ]; then
  if [ -d "$BATCH/variant_calling/muse" ]; then MUSE_BATCH=$BATCH; else MUSE_BATCH=${BATCH}_muse; fi
fi
MUSE=${MUSE:-auto}
MUSE_FILTER=${MUSE_FILTER:-all}
RESCUE_BLOCK=${RESCUE_BLOCK-panel_of_normals,germline,orientation}
case "$MUSE" in
  auto) if [ -d "$MUSE_BATCH/variant_calling/muse" ]; then MUSE=1; else MUSE=0; fi ;;
  1) [ -d "$MUSE_BATCH/variant_calling/muse" ] || { echo "MUSE=1 but $MUSE_BATCH/variant_calling/muse does not exist"; exit 1; } ;;
  0) ;;
  *) echo "MUSE must be auto, 1 or 0"; exit 1 ;;
esac
case "$MUSE_FILTER" in all|PASS) ;; *) echo "MUSE_FILTER must be all or PASS"; exit 1 ;; esac
if [ "$MUSE" = 1 ]; then
  MODE="3callers muse_filter=$MUSE_FILTER rescue_block=$RESCUE_BLOCK"
else
  MODE="2callers"
fi

sarek_container() {  # image sarek used for a process, found via the execution trace and the task's .command.run
  local hash task
  hash=$(grep -h "$1" "$BATCH"/pipeline_info/execution_trace_*.txt | grep -w COMPLETED \
         | grep -oE '\b[0-9a-f]{2}/[0-9a-f]{6}\b' | tail -1 || true)
  if [ -n "$hash" ]; then
    task=$(ls -d "$WORK/$hash"* 2>/dev/null | head -1 || true)
    if [ -n "$task" ]; then grep -oE "[^ '\"]+\.(img|sif)" "$task/.command.run" | head -1 || true; fi
  fi
}

mkdir -p "$OUT/scripts"
cp "$0" "$OUT/scripts/consensus_calls.sbatch" 2>/dev/null || true
echo "batch: $BATCH"; echo "output: $OUT"; echo "mode: $MODE"
[ "$MUSE" = 1 ] && echo "MuSE: $MUSE_BATCH"

# bcftools: sarek's BCFTOOLS_STATS container (also has bgzip/tabix), unless BCFTOOLS points to a local binary
if [ -n "${BCFTOOLS:-}" ]; then
  bt() { "$BCFTOOLS" "$@"; }
else
  BINDS=(-B "/scratch/alpine/$USER" -B "$(readlink -f "/scratch/alpine/$USER")")
  BCF_IMG=$(sarek_container BCFTOOLS_STATS)
  [ -n "$BCF_IMG" ] || { echo "bcftools container not found via $BATCH/pipeline_info"; exit 1; }
  bt() { singularity exec "${BINDS[@]}" "$BCF_IMG" bcftools "$@"; }
fi
bt --version | head -1

# reference for left-alignment: the one post_sarek_qc already linked, else a sarek task dir that staged fasta + fai
REF=${REF:-}
if [ -z "$REF" ] && [ -s "$BATCH/qc/ref/Homo_sapiens_assembly38.fasta.fai" ]; then
  REF=$BATCH/qc/ref/Homo_sapiens_assembly38.fasta
fi
if [ -z "$REF" ]; then
  while read -r fai; do REF=${fai%.fai}; [ -e "$REF" ] && break; REF=; done \
    < <(find "$WORK" -mindepth 3 -maxdepth 3 -name Homo_sapiens_assembly38.fasta.fai)
fi
[ -n "$REF" ] || { echo "no staged fasta+fai found in $WORK (or set REF=)"; exit 1; }
echo "reference: $(readlink -f "$REF")"

# tumor/normal pairs: every pair with a Mutect2 call set, optionally limited to PAIRS
pairs=()
for d in "$BATCH"/variant_calling/mutect2/*_vs_*/; do
  p=$(basename "$d")
  if [ -n "${PAIRS:-}" ] && [[ ",$PAIRS," != *",$p,"* ]]; then continue; fi
  pairs+=("$p")
done
[ "${#pairs[@]}" -gt 0 ] || { echo "no pairs selected (PAIRS=${PAIRS:-})"; exit 1; }
echo "${#pairs[@]} pairs"

consensus_pair() {  # consensus_pair <pair>: writes $OUT/<pair>/
  local P=$1 M2 SS SI TUMOR
  M2=$BATCH/annotation/mutect2/$P/$P.mutect2.filtered_VEP.ann.vcf.gz
  SS=$BATCH/variant_calling/strelka/$P/$P.strelka.somatic_snvs.vcf.gz
  SI=$BATCH/variant_calling/strelka/$P/$P.strelka.somatic_indels.vcf.gz
  for f in "$M2" "$SS" "$SI"; do [ -s "$f" ] || { echo "  MISSING $f"; return 1; }; done
  mkdir -p "$OUT/$P/tmp"
  cd "$OUT/$P/tmp"

  # 1. PASS, split, left-aligned. Each Mutect2 record gets a unique ID so its atoms can be traced back to it.
  bt view -f PASS "$M2" -Ou | bt norm -m -any -f "$REF" -Ou \
    | bt annotate --set-id '%CHROM\_%POS\_%REF\_%FIRST_ALT' -Oz -o m2.vcf.gz
  bt index -f -t m2.vcf.gz
  bt concat -a "$SS" "$SI" -Ou | bt view -f PASS -Ou | bt norm -m -any -f "$REF" -Ou \
    | bt sort -T . -Oz -o st.vcf.gz
  bt index -f -t st.vcf.gz

  # 2. atomize both, then exact matches (position, REF, ALT): 0002 = Mutect2 atoms Strelka2 also called,
  #    0001 = Strelka2-only atoms
  bt norm -a --atom-overlaps . m2.vcf.gz -Ou | bt sort -T . -Oz -o m2.atoms.vcf.gz
  bt norm -a --atom-overlaps . st.vcf.gz -Ou | bt sort -T . -Oz -o st.atoms.vcf.gz
  bt index -f -t m2.atoms.vcf.gz; bt index -f -t st.atoms.vcf.gz
  rm -rf isec
  bt isec -c none -p isec m2.atoms.vcf.gz st.atoms.vcf.gz

  # a Mutect2 record is confirmed when every one of its atoms was matched
  bt query -f '%ID\n' m2.atoms.vcf.gz | sort | uniq -c | awk '{ print $2 "\t" $1 }' > atoms_total.txt
  bt query -f '%ID\n' isec/0002.vcf | sort | uniq -c | awk '{ print $2 "\t" $1 }' > atoms_shared.txt
  awk -F'\t' 'FILENAME == ARGV[1] { shared[$1] = $2; next } shared[$1] == $2 { print $1 }' \
    atoms_shared.txt atoms_total.txt > confirmed_ids.txt

  # 3. consensus VCF: the original (split, left-aligned) Mutect2 records, IDs cleared again
  printf '##consensus=PASS in Mutect2 and Strelka2 (all atoms matched after bcftools norm -m -any -a)\n' > hdr.txt
  if [ -s confirmed_ids.txt ]; then
    bt view -i 'ID=@confirmed_ids.txt' m2.vcf.gz -Ou
  else
    bt view -h m2.vcf.gz -Ou
  fi | bt annotate -x ID -h hdr.txt -Oz -o "../$P.consensus.vcf.gz"
  bt index -f -t "../$P.consensus.vcf.gz"

  # calls table: Mutect2 records (both/mutect2, Mutect2 AF) + Strelka2-only atoms (strelka, VAF from tier-1 counts)
  TUMOR=$(bt view -h m2.vcf.gz | awk -F= '/^##tumor_sample=/ { print $2; exit }')
  {
    printf 'chrom\tpos\tref\talt\ttype\tsupport\ttumor_vaf\n'
    bt query -s "$TUMOR" -f '%ID\t%CHROM\t%POS\t%REF\t%ALT[\t%AF]\n' m2.vcf.gz \
      | awk -F'\t' -v OFS='\t' 'FILENAME == ARGV[1] { ok[$1] = 1; next }
          { print $2, $3, $4, $5, "", ($1 in ok ? "both" : "mutect2"), $6 }' confirmed_ids.txt -
    bt query -s TUMOR -f '%CHROM\t%POS\t%REF\t%ALT[\t%AU\t%CU\t%GU\t%TU\t%TAR\t%TIR]\n' isec/0001.vcf \
      | awk -F'\t' -v OFS='\t' '{
          split($5, a, ","); split($6, c, ","); split($7, g, ","); split($8, t, ",")
          split($9, ref_ind, ","); split($10, alt_ind, ",")
          if (length($3) == 1 && length($4) == 1 && $5 != ".") {
            n["A"] = a[1]; n["C"] = c[1]; n["G"] = g[1]; n["T"] = t[1]
            dp = a[1] + c[1] + g[1] + t[1]; vaf = dp > 0 ? n[$4] / dp : "NA"
          } else {
            dp = ref_ind[1] + alt_ind[1]; vaf = ($10 != "." && dp > 0) ? alt_ind[1] / dp : "NA"
          }
          print $1, $2, $3, $4, "", "strelka", (vaf == "NA" ? vaf : sprintf("%.4f", vaf)) }'
  } | awk -F'\t' -v OFS='\t' 'NR == 1 { print; next }
        { $5 = (length($3) == 1 && length($4) == 1) ? "SNV" : (length($3) == length($4) ? "MNV" : "indel"); print }' \
    > "../$P.calls.tsv"

  cd "$OUT/$P"
  rm -rf tmp
}

strelka_vaf() {  # strelka_vaf <vcf>: CHROM POS REF ALT tumor_VAF from Strelka2 tier-1 counts (sample TUMOR)
  bt query -s TUMOR -f '%CHROM\t%POS\t%REF\t%ALT[\t%AU\t%CU\t%GU\t%TU\t%TAR\t%TIR]\n' "$1" \
    | awk -F'\t' -v OFS='\t' '{
        split($5, a, ","); split($6, c, ","); split($7, g, ","); split($8, t, ",")
        split($9, ref_ind, ","); split($10, alt_ind, ",")
        if (length($3) == 1 && length($4) == 1 && $5 != ".") {
          n["A"] = a[1]; n["C"] = c[1]; n["G"] = g[1]; n["T"] = t[1]
          dp = a[1] + c[1] + g[1] + t[1]; vaf = dp > 0 ? n[$4] / dp : "NA"
        } else {
          dp = ref_ind[1] + alt_ind[1]; vaf = ($10 != "." && dp > 0) ? alt_ind[1] / dp : "NA"
        }
        print $1, $2, $3, $4, (vaf == "NA" ? vaf : sprintf("%.4f", vaf)) }'
}

consensus_pair3() {  # consensus_pair3 <pair>: 2-of-3 SNVs (Mutect2/Strelka2/MuSE), indels Mutect2 + Strelka2
  local P=$1 M2 SS SI MU TUMOR
  M2=$BATCH/annotation/mutect2/$P/$P.mutect2.filtered_VEP.ann.vcf.gz
  SS=$BATCH/variant_calling/strelka/$P/$P.strelka.somatic_snvs.vcf.gz
  SI=$BATCH/variant_calling/strelka/$P/$P.strelka.somatic_indels.vcf.gz
  MU=$MUSE_BATCH/annotation/muse/$P/$P.muse_VEP.ann.vcf.gz          # VEP-annotated if the MuSE run had vep
  [ -s "$MU" ] || MU=$MUSE_BATCH/variant_calling/muse/$P/$P.muse.vcf.gz
  for f in "$M2" "$SS" "$SI" "$MU"; do [ -s "$f" ] || { echo "  MISSING $f"; return 1; }; done
  mkdir -p "$OUT/$P/tmp"
  cd "$OUT/$P/tmp"

  # 1. Mutect2: EVERY record (PASS or not; FILTER kept), split + left-aligned, unique ID per record.
  #    Strelka2: PASS. MuSE: SNVs, PASS only or all tiers (MUSE_FILTER).
  bt norm -m -any -f "$REF" "$M2" -Ou \
    | bt annotate --set-id '%CHROM\_%POS\_%REF\_%FIRST_ALT' -Oz -o m2.vcf.gz
  bt index -f -t m2.vcf.gz
  bt concat -a "$SS" "$SI" -Ou | bt view -f PASS -Ou | bt norm -m -any -f "$REF" -Ou \
    | bt sort -T . -Oz -o st.vcf.gz
  bt index -f -t st.vcf.gz
  if [ "$MUSE_FILTER" = PASS ]; then bt view -f PASS "$MU" -Ou; else bt view "$MU" -Ou; fi \
    | bt norm -m -any -f "$REF" -Ou | bt view -v snps -Ou | bt sort -T . -Oz -o mu.vcf.gz
  bt index -f -t mu.vcf.gz

  # 2. atomize (Mutect2 MNVs -> SNVs), then which callers have each atom: mask = Mutect2(any FILTER) Strelka2 MuSE
  local x
  for x in m2 st mu; do
    bt norm -a --atom-overlaps . $x.vcf.gz -Ou | bt sort -T . -Oz -o $x.atoms.vcf.gz
    bt index -f -t $x.atoms.vcf.gz
  done
  bt isec -c none -n+1 m2.atoms.vcf.gz st.atoms.vcf.gz mu.atoms.vcf.gz > sites.txt   # CHROM POS REF ALT mask

  # 3. one decision per Mutect2 record. Per atom: SNV ok if >= 2 of (Mutect2 PASS, Strelka2, MuSE);
  #    indel ok if Mutect2 PASS and Strelka2. A record is consensus if all its atoms are ok; a non-PASS record
  #    that becomes consensus is a rescue, refused if any of its filters is in RESCUE_BLOCK.
  #    Records nobody but a non-PASS Mutect2 supports are dropped (the bulk of Mutect2's VCF).
  #    out: id m2pass strelka(all atoms) muse(all atoms) consensus rescued mutect2_filter strelka(any atom) muse(any atom)
  bt query -f '%ID\t%CHROM\t%POS\t%REF\t%ALT\t%FILTER\n' m2.atoms.vcf.gz \
    | awk -F'\t' -v OFS='\t' -v block="$RESCUE_BLOCK" '
        FILENAME == ARGV[1] { mask[$1 SUBSEP $2 SUBSEP $3 SUBSEP $4] = $5; next }
        {
          id = $1; m = mask[$2 SUBSEP $3 SUBSEP $4 SUBSEP $5]
          s = substr(m, 2, 1) + 0; u = substr(m, 3, 1) + 0; pass = ($6 == "PASS")
          ok = (length($4) == 1 && length($5) == 1) ? (pass + s + u >= 2) : (pass && s)
          if (!(id in seen)) { seen[id] = 1; order[++n] = id; flt[id] = $6; P[id] = pass; S[id] = 1; U[id] = 1; O[id] = 1 }
          if (!s) S[id] = 0; if (!u) U[id] = 0; if (!ok) O[id] = 0
          if (s) SA[id] = 1; if (u) UA[id] = 1
        }
        END {
          nb = split(block, b, ","); for (i = 1; i <= nb; i++) blk[b[i]] = 1
          for (j = 1; j <= n; j++) {
            id = order[j]
            if (!P[id] && !SA[id] && !UA[id]) continue
            ok = O[id]; resc = ok && !P[id]
            if (resc) { nf = split(flt[id], f, ";"); for (i = 1; i <= nf; i++) if (f[i] in blk) { ok = 0; resc = 0 } }
            print id, P[id], S[id], U[id], ok, resc, flt[id], SA[id] + 0, UA[id] + 0
          }
        }' sites.txt - > decisions.tsv
  awk -F'\t' '$5 == 1 { print $1 }' decisions.tsv > confirmed_ids.txt

  # 4. consensus VCF: Mutect2 records (VEP CSQ, tumor/normal AD/AF intact); rescued ones set to PASS with
  #    INFO/M2_FILTER; every record gets INFO/CALLERS
  if [ -s confirmed_ids.txt ]; then
    bt view -i 'ID=@confirmed_ids.txt' m2.vcf.gz
  else
    bt view -h m2.vcf.gz
  fi | awk -F'\t' -v OFS='\t' -v mode="$MODE" '
      FILENAME == ARGV[1] { c = ($2 ? "mutect2" : "")
                            if ($3) c = c (c ? "+" : "") "strelka"; else if ($8) c = c (c ? "+" : "") "strelka_partial"
                            if ($4) c = c (c ? "+" : "") "muse";    else if ($9) c = c (c ? "+" : "") "muse_partial"
                            callers[$1] = c; next }
      /^##/ { print; next }
      /^#CHROM/ {
        print "##consensus=" mode ": SNVs >=2 of Mutect2 PASS/Strelka2 PASS/MuSE; indels Mutect2 PASS + Strelka2 PASS"
        print "##INFO=<ID=CALLERS,Number=1,Type=String,Description=\"Callers supporting this record (+-joined); _partial = that caller confirmed only some atoms of a Mutect2 MNV\">"
        print "##INFO=<ID=M2_FILTER,Number=.,Type=String,Description=\"Mutect2 FILTER before rescue by Strelka2 + MuSE\">"
        print; next }
      {
        if ($7 != "PASS") { f = $7; gsub(";", ",", f); $8 = ($8 == "." ? "" : $8 ";") "M2_FILTER=" f; $7 = "PASS" }
        $8 = ($8 == "." ? "" : $8 ";") "CALLERS=" callers[$3]
        print
      }' decisions.tsv - \
    | bt annotate -x ID -Oz -o "../$P.consensus.vcf.gz"
  bt index -f -t "../$P.consensus.vcf.gz"

  # Strelka2 + MuSE SNVs with no Mutect2 record at all: MuSE's records (VEP CSQ if annotated), separate file
  bt isec -c none -n~110 -w1 mu.vcf.gz st.atoms.vcf.gz m2.atoms.vcf.gz -Oz -o "../$P.consensus_no_mutect2.vcf.gz"
  bt index -f -t "../$P.consensus_no_mutect2.vcf.gz"

  # 5. calls table. Rows: Mutect2 records with any support (from decisions), Strelka2 atoms Mutect2 never
  #    emitted, MuSE atoms neither other caller emitted.
  TUMOR=$(bt view -h m2.vcf.gz | awk -F= '/^##tumor_sample=/ { print $2; exit }')
  bt isec -c none -n~10 -w1 st.atoms.vcf.gz m2.atoms.vcf.gz -Oz -o st_only.vcf.gz
  bt isec -c none -n~100 -w1 mu.atoms.vcf.gz m2.atoms.vcf.gz st.atoms.vcf.gz -Oz -o mu_only.vcf.gz
  cut -f1 decisions.tsv > decision_ids.txt
  {
    printf 'chrom\tpos\tref\talt\ttype\tsupport\ttumor_vaf\tcallers\tconsensus\tmutect2_filter\n'
    if [ -s decision_ids.txt ]; then
      bt query -s "$TUMOR" -i 'ID=@decision_ids.txt' -f '%ID\t%CHROM\t%POS\t%REF\t%ALT[\t%AF]\n' m2.vcf.gz \
        | awk -F'\t' -v OFS='\t' '
            FILENAME == ARGV[1] { d[$1] = $0; next }
            ($1 in d) {
              split(d[$1], r, "\t")   # id m2pass strelka muse consensus rescued filter strelka_any muse_any
              sup = (r[2] && r[3]) ? "both" : r[2] ? "mutect2" : r[3] ? "strelka" : r[4] ? "muse" : "partial"
              c = (r[2] ? "mutect2" : "")
              if (r[3]) c = c (c ? "+" : "") "strelka"; else if (r[8]) c = c (c ? "+" : "") "strelka_partial"
              if (r[4]) c = c (c ? "+" : "") "muse";    else if (r[9]) c = c (c ? "+" : "") "muse_partial"
              print $2, $3, $4, $5, "", sup, $6, c, r[5], r[7] }' decisions.tsv -
    fi
    strelka_vaf st_only.vcf.gz | awk -F'\t' -v OFS='\t' '
        FILENAME == ARGV[1] { mask[$1 SUBSEP $2 SUBSEP $3 SUBSEP $4] = $5; next }
        { u = substr(mask[$1 SUBSEP $2 SUBSEP $3 SUBSEP $4], 3, 1) + 0; snv = (length($3) == 1 && length($4) == 1)
          print $1, $2, $3, $4, "", "strelka", $5, (u ? "strelka+muse" : "strelka"), (u && snv ? 1 : 0), "absent" }' sites.txt -
    bt query -f '%CHROM\t%POS\t%REF\t%ALT\n' mu_only.vcf.gz \
      | awk -F'\t' -v OFS='\t' '{ print $1, $2, $3, $4, "", "muse", "NA", "muse", 0, "absent" }'
  } | awk -F'\t' -v OFS='\t' 'NR == 1 { print; next }
        { $5 = (length($3) == 1 && length($4) == 1) ? "SNV" : (length($3) == length($4) ? "MNV" : "indel"); print }' \
    > "../$P.calls.tsv"

  cd "$OUT/$P"
  rm -rf tmp
}

for P in "${pairs[@]}"; do
  if [ -z "${FORCE:-}" ] && [ -s "$OUT/$P/$P.consensus.vcf.gz.tbi" ] && [ -s "$OUT/$P/$P.calls.tsv" ] \
     && [ "$(cat "$OUT/$P/.mode" 2>/dev/null || echo 2callers)" = "$MODE" ]; then
    echo "$P: already done"; continue
  fi
  echo "$P"
  # clear this pair's previous output first, so a failure cannot leave stale files for the summary to pick up
  rm -rf "$OUT/$P/.mode" "$OUT/$P/tmp" "$OUT/$P/$P".consensus.vcf.gz* "$OUT/$P/$P".consensus_no_mutect2.vcf.gz* "$OUT/$P/$P.calls.tsv"
  # subshell with set -e: bash ignores set -e inside a function called as `f || ...`, so a failing bcftools
  # step would otherwise go unnoticed and leave partial output
  set +e
  ( set -e; if [ "$MUSE" = 1 ]; then consensus_pair3 "$P"; else consensus_pair "$P"; fi )
  rc=$?
  set -e
  if [ "$rc" = 0 ]; then echo "$MODE" > "$OUT/$P/.mode"; else echo "  FAILED $P (exit $rc)"; fi
done

# batch tables over every pair with output (not only this run's PAIRS)
cd "$OUT"
{
  printf 'pair\tmode\tmutect2\tconsensus\tconsensus_snv\tconsensus_mnv\tconsensus_indel'
  printf '\tmutect2_only\tstrelka_only\tsnv_concordance\tindel_concordance'
  printf '\trescued\tconsensus_no_mutect2\tmuse_snv\n'
  for f in */*.calls.tsv; do
    mode=$(cut -d' ' -f1 "$(dirname "$f")/.mode" 2>/dev/null || echo 2callers)
    awk -F'\t' -v OFS='\t' -v pair="$(basename "$f" .calls.tsv)" -v mode="$mode" '
      NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; three = ("consensus" in c); next }
      {
        ty = $c["type"]; sup = $c["support"]; t = (ty == "indel") ? "indel" : "snv"   # MNVs count with SNVs
        if (sup == "both" || sup == "mutect2") m2++
        if (sup == "mutect2") m2only++; if (sup == "strelka") stonly++
        # Mutect2 PASS vs Strelka2 concordance, same definition in both modes: both / (either of the two)
        if (sup != "muse" && sup != "partial") { u[t]++; if (sup == "both") sh[t]++ }
        if (three) {
          absent = ($c["mutect2_filter"] == "absent")
          if ($c["consensus"] == 1 && !absent) { cons++; ct[ty]++ }
          if ($c["consensus"] == 1 && absent) noM2++
          if ($c["consensus"] == 1 && !absent && $c["mutect2_filter"] != "PASS") resc++
          if ($c["callers"] ~ /muse/ && ty == "SNV") mu++
        } else if (sup == "both") { cons++; ct[ty]++ }
      }
      END {
        sc = u["snv"] ? sprintf("%.3f", sh["snv"] / u["snv"]) : "NA"
        ic = u["indel"] ? sprintf("%.3f", sh["indel"] / u["indel"]) : "NA"
        print pair, mode, m2 + 0, cons + 0, ct["SNV"] + 0, ct["MNV"] + 0, ct["indel"] + 0, m2only + 0, stonly + 0, sc, ic,
              (three ? resc + 0 : "NA"), (three ? noM2 + 0 : "NA"), (three ? mu + 0 : "NA") }' "$f"
  done
} > "${NAME}_consensus_summary.tsv"
{
  printf 'pair\t'; head -1 "$(ls */*.calls.tsv | head -1)"
  for f in */*.calls.tsv; do tail -n +2 "$f" | sed "s/^/$(basename "$f" .calls.tsv)\t/"; done
} | gzip -c > "${NAME}_calls.tsv.gz"

column -t "${NAME}_consensus_summary.tsv"
echo "pairs with output: $(ls -d */*.consensus.vcf.gz 2>/dev/null | wc -l) / ${#pairs[@]} selected"
