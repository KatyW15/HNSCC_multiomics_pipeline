#!/usr/bin/env bash
# VIRUSBreakend on one WGS CRAM (HPV_DETECTION, WGS branch; process VIRUSBREAKEND). Runs inside the
# gridss/gridss:2.13.2 container. Ported from notes/sarek/hpv_detection/hpv_detection.sbatch (vb step).
#
#   hpv_virusbreakend_sample.sh --id S --patient P --tissue tumor|normal --clinical positive|negative|unknown \
#     --cram S.md.cram --cram-stats S.md.cram.stats --mosdepth S.md.mosdepth.summary.txt \
#     --host-ref <prepared dir> --db <virusbreakenddb dir> --threads N
#
# Writes to the current directory:
#   S.virusbreakend.vcf, S.virusbreakend.vcf.summary.tsv   VIRUSBreakend output (summary empty = no virus)
#   S.integrations_raw.tsv   CHROM POS ALT QUAL FILTER BEALN VF BVF of every VCF record (parsed by hpv_wgs_tables.R)
#   S.hpv_sample.tsv         sample_id patient tissue clinical_hpv total_reads human_depth vb_status
#
# Why the extra steps (all seen on batch1_final, 2026-12):
#   - The CRAMs must be sarek's MARKDUPLICATES CRAMs: the recalibrated ones drop read pairs with no genomic
#     position, i.e. pairs where both mates are viral.
#   - The container has no `bc`, which virusbreakend uses for its LOW_VIRAL_COVERAGE / UNCLEAR_TAXID_ASSIGNMENT
#     checks (without it both silently pass): an awk stand-in goes first on PATH.
#   - htslib tools in virusbreakend read the CRAM without a reference argument: REF_PATH points them at the
#     md5-named reference cache built by hpv_prepare_host_ref.sh.
#   - virusbreakend runs `gridss -s setupreference` on the host reference, which takes a lock next to the fasta;
#     each task therefore gets its own directory of links to the prepared reference, so parallel tasks never meet.
#   - No virus with >= 50 reads (or >= 10% genome coverage) is a normal result: virusbreakend exits 0 with a
#     header-only VCF and an EMPTY summary.tsv. That is vb_status no_virus, not a failure.
set -euo pipefail

while [ $# -gt 0 ]; do
  case $1 in
    --id) ID=$2 ;; --patient) PATIENT=$2 ;; --tissue) TISSUE=$2 ;; --clinical) CLINICAL=$2 ;;
    --cram) CRAM=$2 ;; --cram-stats) STATS=$2 ;; --mosdepth) MOSDEPTH=$2 ;;
    --host-ref) HOSTREF=$2 ;; --db) DB=$2 ;; --threads) THREADS=$2 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
  shift 2
done
for v in ID PATIENT TISSUE CLINICAL CRAM STATS MOSDEPTH HOSTREF DB THREADS; do
  [ -n "${!v:-}" ] || { echo "missing --$(echo "$v" | tr 'A-Z' 'a-z')" >&2; exit 2; }
done

# Alpine's login profile can export a bash function "which" that Ubuntu's which rejects; virusbreakend's
# "which kraken2" would then report kraken2 missing
unset -f which 2>/dev/null || true

# bc stand-in: virusbreakend only pipes comparisons to bc ("x < y", "( 100 * a / b ) < t") and tests for 1
mkdir -p shim
cat > shim/bc <<'BC'
#!/bin/sh
e=$(cat)
awk "BEGIN { print (($e) ? 1 : 0) }"
BC
chmod +x shim/bc
export PATH="$PWD/shim:$PATH"
[ "$( { echo "96.5 < 50" | bc; echo " ( 100 * 59 / 100 ) < 60 " | bc; } | tr -d '\n')" = "01" ] \
  || { echo "bc stand-in does not work" >&2; exit 1; }

# private links to the prepared host reference (see header)
HR=$(cd "$HOSTREF" && pwd -P)
FASTA=$(cat "$HR/fasta_name")
mkdir -p hostref
for f in "$HR"/"$FASTA"* "$HR/${FASTA%.*}.dict"; do ln -sf "$f" "hostref/$(basename "$f")"; done
REF=$PWD/hostref/$FASTA
for e in fai bwt amb ann pac sa; do
  [ -s "$REF.$e" ] || { echo "prepared host reference lacks $FASTA.$e ($HR)" >&2; exit 1; }
done
export REF_PATH="$HR/ref_cache/%2s/%2s/%s" REF_CACHE="$HR/ref_cache/%2s/%2s/%s"

JAR=${GRIDSS_JAR:-$(ls /opt/gridss/gridss*jar-with-dependencies.jar 2>/dev/null | head -1)}
[ -n "$JAR" ] || { echo "GRIDSS jar not found in the container" >&2; exit 1; }
mkdir -p tmp
export TMPDIR=$PWD/tmp

VCF=$ID.virusbreakend.vcf
SUM=$VCF.summary.tsv
virusbreakend --kraken2db "$DB" --reference "$REF" --jar "$JAR" --threads "$THREADS" \
  --workingdir "$PWD" --output "$PWD/$VCF" "$CRAM"
# virusbreakend can exit 0 after a configuration error without writing anything; a summary file (possibly
# empty) means it finished
[ -e "$SUM" ] || { echo "$ID: virusbreakend wrote no summary, see the log above" >&2; exit 1; }
if [ -s "$SUM" ]; then STATUS=ok; else STATUS=no_virus; fi

printf 'CHROM\tPOS\tALT\tQUAL\tFILTER\tBEALN\tVF\tBVF\n' > "$ID.integrations_raw.tsv"
if [ "$STATUS" = ok ]; then
  hdr=$(bcftools view -h "$VCF")
  fmt='%CHROM\t%POS\t%ALT\t%QUAL\t%FILTER'
  for tag in BEALN VF BVF; do
    if grep -q "^##INFO=<ID=$tag," <<< "$hdr"; then fmt="$fmt\t%INFO/$tag"; else fmt="$fmt\t."; fi
  done
  bcftools query -f "$fmt\n" "$VCF" >> "$ID.integrations_raw.tsv"
fi

total=$(awk -F'\t' '$1 == "SN" && $2 == "raw total sequences:" { print $3; exit }' "$STATS")
depth=$(awk -F'\t' '$1 == "total" { print $4; exit }' "$MOSDEPTH")
printf 'sample_id\tpatient\ttissue\tclinical_hpv\ttotal_reads\thuman_depth\tvb_status\n%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
  "$ID" "$PATIENT" "$TISSUE" "$CLINICAL" "${total:-NA}" "${depth:-NA}" "$STATUS" > "$ID.hpv_sample.tsv"
rm -rf tmp
echo "$ID: $STATUS"
