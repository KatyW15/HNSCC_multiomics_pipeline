#!/usr/bin/env bash
# One-time host reference for VIRUSBreakend (HPV_DETECTION, WGS branch; process HPV_PREPARE_HOST_REF). Runs in
# the gridss/gridss:2.13.2 container (bwa, samtools, md5sum, awk).
#
#   hpv_prepare_host_ref.sh --fasta F.fasta --fai F.fasta.fai --dict F.dict [--bwa-index <dir>] --out <dir>
#
# --fasta must be the reference the CRAMs were written with (sarek --genome GATK.GRCh38:
# Homo_sapiens_assembly38.fasta). --bwa-index: a folder holding a bwa index of that fasta under any prefix
# (iGenomes names it <fasta>.64.*); without it one is built (~1.5 h).
#
# <out> gets real copies (not links: symlink targets outside the task are not mounted in the container) of
#   <fasta>, <fasta>.fai, <base>.dict and <fasta>.dict, <fasta>.{amb,ann,bwt,pac,sa}   (GRIDSS's naming)
#   ref_cache/        htslib md5 reference cache (one file per contig), for reading the CRAMs without -T
#   fasta_name        the fasta's file name, read by hpv_virusbreakend_sample.sh
set -euo pipefail
BWA=""
while [ $# -gt 0 ]; do
  case $1 in
    --fasta) FASTA=$2 ;; --fai) FAI=$2 ;; --dict) DICT=$2 ;; --bwa-index) BWA=$2 ;; --out) OUT=$2 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
  shift 2
done
N=$(basename "$FASTA")
mkdir -p "$OUT"
cp -L "$FASTA" "$OUT/$N"
cp -L "$FAI" "$OUT/$N.fai"
cp -L "$DICT" "$OUT/${N%.*}.dict"
cp -L "$DICT" "$OUT/$N.dict"
if [ -n "$BWA" ]; then
  bwt=$(ls "$BWA"/*.bwt 2>/dev/null | head -1 || true)
  [ -n "$bwt" ] || { echo "no *.bwt in $BWA" >&2; exit 1; }
  pre=${bwt%.bwt}
  for e in amb ann bwt pac sa; do cp -L "$pre.$e" "$OUT/$N.$e"; done
  echo "bwa index: copied from $pre.*"
else
  echo "bwa index: building (no --bwa-index given)"
  bwa index "$OUT/$N"
fi
for e in fai amb ann bwt pac sa; do [ -s "$OUT/$N.$e" ] || { echo "missing $OUT/$N.$e" >&2; exit 1; }; done

# htslib reference cache: the layout of samtools' seq_cache_populate.pl (md5 of the upper-cased sequence)
mkdir -p "$OUT/ref_cache/tmp"
awk -v d="$OUT/ref_cache/tmp" '/^>/ { if (f) close(f); f = d "/" (++n) ".seq"; printf "" > f; next }
                               { printf "%s", toupper($0) > f }' "$OUT/$N"
for f in "$OUT"/ref_cache/tmp/*.seq; do
  m=$(md5sum < "$f" | cut -c1-32)
  mkdir -p "$OUT/ref_cache/${m:0:2}/${m:2:2}"
  mv "$f" "$OUT/ref_cache/${m:0:2}/${m:2:2}/${m:4}"
done
rmdir "$OUT/ref_cache/tmp"
# every contig of the fasta must be in the cache (its md5 = the M5 tag sarek wrote into the CRAM header)
nc=$(grep -c '^>' "$OUT/$N"); nf=$(find "$OUT/ref_cache" -type f | wc -l | tr -d ' ')
[ "$nc" = "$nf" ] || { echo "reference cache has $nf files for $nc contigs" >&2; exit 1; }
printf '%s\n' "$N" > "$OUT/fasta_name"
echo "host reference ready: $OUT ($nc contigs)"
