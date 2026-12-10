#!/bin/bash
# One-time software/reference setup for every post-sarek step of the HNSCC WGS analysis on Alpine.
# All setup lives in this one script, one section per module, so a single job sets everything up.
# Safe to rerun: a module that is already complete is only checked, not reinstalled.
#
#   sbatch Alpine_setup_postSarek.sh                                     # set up every module
#   sbatch --export=ALL,MODULES=r_env Alpine_setup_postSarek.sh          # only some modules (comma-separated)
#   sbatch --export=ALL,FORCE=1 Alpine_setup_postSarek.sh                # redo modules marked complete
#   MODE=check bash Alpine_setup_postSarek.sh                            # report status only. On a login node (no
#                                                                        # apptainer) only checks that files exist;
#                                                                        # on a compute node it also runs each test
#
# The script finds its own folder (it needs hnscc_env.sh and r_packages.R next to it), so it can be submitted
# from anywhere. Interactive alternative: `acompile --ntasks=4 --time=04:00:00`, then `bash Alpine_setup_postSarek.sh`.
# Needs internet access. Installs under $HNSCC_SW (default /projects/$USER/software/hnscc). Completed modules
# are marked in $HNSCC_SW/setup_status/<module>.ok; analysis scripts check those markers (hnscc_require_setup).
#
# Modules
#   r_env    R 4.5 / Bioconductor 3.22 container + R packages (r_packages.R): CHORD, wgs_figures.R, oncoprint
#            ~2 GB image + ~3 GB packages, 1-2 h the first time
#   msisensorpro  msisensor-pro 1.3.0 container (same as sarek 3.9.0) + the GATK.GRCh38 reference FASTA (~3.2 GB, from
#            iGenomes, or REF_FASTA_SRC=<local copy>) + a microsatellite list scanned from it (chr1-22, X, Y). Needed
#            because iGenomes' GATK.GRCh38 list is built on GRCh37. About an hour. Pass the list to sarek with
#            --msisensorpro_scan $HNSCC_SW/msisensorpro/GATK.GRCh38.msisensorpro_scan.list
#   clinvar  bcftools 1.22 container + ClinVar GRCh38 VCF from NCBI (newest weekly release, or CLINVAR_RELEASE=YYYYMMDD),
#            md5-checked, chromosomes renamed to chr1..chrM, indexed; spot check BRCA1 c.5266dupC = Pathogenic.
#            Link: $HNSCC_SW/clinvar/clinvar_GRCh38.chr.vcf.gz (+ version.txt). ~200 MB, a few minutes. For the germline
#            table (ClinVar significance + review stars). FORCE=1 MODULES=clinvar updates to the newest release.
#   oncokb   Python 3.12 container + MSK oncokb-annotator v4.1.0 (pinned commit) + its Python packages, then a test
#            lookup with your token. The token stays OUTSIDE this script: put it in ~/.oncokb_token and
#            chmod 600 it before running (or set ONCOKB_TOKEN_FILE=). ~200 MB, a few minutes. Used by oncokb/oncokb.sbatch
#
# Adding a module: write module_<name>() below (taking "install" or "check", returning non-zero on failure),
# add <name> to ALL_MODULES, and list it above.
#SBATCH --job-name=Alpine_setup_postSarek
#SBATCH --partition=acpu
#SBATCH --account=amc-general
#SBATCH --qos=cpu-normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=Alpine_setup_postSarek_%j.log
set -euo pipefail

ALL_MODULES=(r_env oncokb clinvar msisensorpro)

# ---------------------------------------------------------------- locate this script's folder
script_dir() {
  # 1. the folder this file was run from, when hnscc_env.sh is there (bash path/to/script.sh, also inside acompile/srun,
  #    where SLURM_JOB_ID is set but Slurm's Command= is the interactive shell, not this script)
  local here
  here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
  if [ -f "$here/hnscc_env.sh" ]; then echo "$here"; return; fi
  # 2. under sbatch the script runs from a spool copy, so ask Slurm for the submitted path
  if [ -n "${SLURM_JOB_ID:-}" ] && command -v scontrol >/dev/null 2>&1; then
    local cmd
    cmd=$(scontrol show job "$SLURM_JOB_ID" 2>/dev/null | sed -n 's/^ *Command=//p' | head -1)
    if [ -n "$cmd" ] && [ -f "$cmd" ]; then dirname "$(readlink -f "$cmd")"; return; fi
  fi
  # 3. the submit folder (set SRC= if this is wrong)
  echo "${SLURM_SUBMIT_DIR:-$here}"
}
SRC=${SRC:-$(script_dir)}
MODE=${MODE:-install}
MODULES=${MODULES:-all}
FORCE=${FORCE:-0}
for f in hnscc_env.sh r_packages.R; do
  [ -f "$SRC/$f" ] || { echo "ERROR: $SRC/$f not found (script folder detected as $SRC; set SRC= to override)."; exit 1; }
done
# shellcheck source=hnscc_env.sh
source "$SRC/hnscc_env.sh"
HNSCC_BINDS+=(-B "$SRC")
STATUS_DIR=$HNSCC_SW/setup_status
mkdir -p "$STATUS_DIR"

echo "Alpine_setup_postSarek | mode=$MODE modules=$MODULES force=$FORCE | $(date -Iseconds) | $(hostname)"
echo "script folder: $SRC"
echo "software root: $HNSCC_SW"
if [ "$MODE" = install ]; then
  case "$(hostname)" in login*) echo "ERROR: installing on a login node; submit with sbatch (or use acompile)."; exit 1 ;; esac
fi

# ================================================================= modules
module_r_env() {  # $1 = install | check
  [ -n "$SING" ] || { echo "  neither singularity nor apptainer found"; return 1; }
  echo "  runtime: $SING ($("$SING" --version))"
  if [ ! -s "$R_IMG" ]; then
    [ "$1" = check ] && { echo "  MISSING image $R_IMG"; return 1; }
    mkdir -p "$(dirname "$R_IMG")" "$SINGULARITY_CACHEDIR" "$SINGULARITY_TMPDIR"
    echo "  pulling $R_IMG_URI"
    "$SING" pull "$R_IMG.tmp" "$R_IMG_URI" || { echo "  image pull failed"; rm -f "$R_IMG.tmp"; return 1; }
    mv "$R_IMG.tmp" "$R_IMG"
  fi
  echo "  image: $R_IMG"
  if [ "$1" = install ]; then
    mkdir -p "$R_LIB"
    printf '.libPaths(c(Sys.getenv("HNSCC_R_LIB"), .libPaths()))\n' > "$R_PROFILE"
    hnscc_R "$SRC/r_packages.R" install || return 1
  else
    [ -f "$R_PROFILE" ] || { echo "  MISSING $R_PROFILE"; return 1; }
    hnscc_R "$SRC/r_packages.R" check
  fi
}

module_oncokb() {  # $1 = install | check
  [ -n "$SING" ] || { echo "  neither singularity nor apptainer found"; return 1; }
  local runner="$SRC/../oncokb/oncokb_run.py"
  [ -f "$runner" ] || { echo "  MISSING $runner (upload the oncokb/ folder next to Alpine_setup_postSarek/)"; return 1; }
  if [ ! -s "$PY_IMG" ]; then
    [ "$1" = check ] && { echo "  MISSING image $PY_IMG"; return 1; }
    mkdir -p "$(dirname "$PY_IMG")" "$SINGULARITY_CACHEDIR" "$SINGULARITY_TMPDIR"
    echo "  pulling $PY_IMG_URI"
    "$SING" pull "$PY_IMG.tmp" "$PY_IMG_URI" || { echo "  image pull failed"; rm -f "$PY_IMG.tmp"; return 1; }
    mv "$PY_IMG.tmp" "$PY_IMG"
  fi
  echo "  image: $PY_IMG"
  if [ "$1" = install ]; then
    mkdir -p "$ONCOKB_DIR"
    if [ ! -f "$ONCOKB_ANNOTATOR/MafAnnotator.py" ]; then
      echo "  downloading oncokb-annotator $ONCOKB_SHA"
      curl -fsSL "https://github.com/oncokb/oncokb-annotator/archive/$ONCOKB_SHA.tar.gz" -o "$ONCOKB_DIR/annotator.tgz" &&
        tar xzf "$ONCOKB_DIR/annotator.tgz" -C "$ONCOKB_DIR" || { echo "  download failed"; return 1; }
      rm -f "$ONCOKB_DIR/annotator.tgz"
    fi
    echo "  installing its Python packages into $ONCOKB_PYLIB"
    rm -rf "$ONCOKB_PYLIB.tmp"
    hnscc_py -m pip install --quiet --no-cache-dir --disable-pip-version-check --target "$ONCOKB_PYLIB.tmp" \
      -r "$ONCOKB_ANNOTATOR/requirements/common.txt" || { echo "  pip install failed"; rm -rf "$ONCOKB_PYLIB.tmp"; return 1; }
    rm -rf "$ONCOKB_PYLIB"; mv "$ONCOKB_PYLIB.tmp" "$ONCOKB_PYLIB"
  fi
  [ -f "$ONCOKB_ANNOTATOR/MafAnnotator.py" ] || { echo "  MISSING $ONCOKB_ANNOTATOR"; return 1; }
  [ -d "$ONCOKB_PYLIB" ] || { echo "  MISSING $ONCOKB_PYLIB"; return 1; }
  echo "  annotator: $ONCOKB_ANNOTATOR"
  if [ ! -f "$ONCOKB_TOKEN_FILE" ]; then
    echo "  MISSING token file $ONCOKB_TOKEN_FILE: put the OncoKB API token there, chmod 600 it, and rerun"
    echo "  (software is installed; only the token check is left)"
    return 1
  fi
  hnscc_py "$runner" --annotator "$ONCOKB_ANNOTATOR" --token-file "$ONCOKB_TOKEN_FILE" check
}

# GRCh38 primary chromosomes: ClinVar name, GATK.GRCh38 name, length. ClinVar records on other contigs
# (about 50 on NT_/NW_ patch scaffolds) are dropped: those contigs are not in the GATK reference.
CLINVAR_CONTIGS="1 chr1 248956422
2 chr2 242193529
3 chr3 198295559
4 chr4 190214555
5 chr5 181538259
6 chr6 170805979
7 chr7 159345973
8 chr8 145138636
9 chr9 138394717
10 chr10 133797422
11 chr11 135086622
12 chr12 133275309
13 chr13 114364328
14 chr14 107043718
15 chr15 101991189
16 chr16 90338345
17 chr17 83257441
18 chr18 80373285
19 chr19 58617616
20 chr20 64444167
21 chr21 46709983
22 chr22 50818468
X chrX 156040895
Y chrY 57227415
MT chrM 16569"
CLINVAR_URL=${CLINVAR_URL:-https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38}

clinvar_spot_check() {  # $1 = VCF. BRCA1 c.5266dupC (rs80357906), expert-panel Pathogenic: proves names, coordinates, fields
  local hit
  hit=$(hnscc_bcftools query -r chr17:43057062 -i 'REF="T" && ALT="TG"' \
          -f '%CHROM:%POS %REF>%ALT %INFO/CLNSIG %INFO/CLNREVSTAT %INFO/GENEINFO\n' "$1") || return 1
  echo "  spot check: $hit"
  case "$hit" in *Pathogenic*BRCA1*) return 0 ;; esac
  echo "  spot check FAILED: expected BRCA1 chr17:43057062 T>TG Pathogenic"; return 1
}

module_clinvar() {  # $1 = install | check
  [ -n "$SING" ] || { echo "  neither singularity nor apptainer found"; return 1; }
  if [ ! -s "$BCF_IMG" ]; then
    [ "$1" = check ] && { echo "  MISSING image $BCF_IMG"; return 1; }
    mkdir -p "$(dirname "$BCF_IMG")" "$SINGULARITY_CACHEDIR" "$SINGULARITY_TMPDIR"
    echo "  pulling $BCF_IMG_URI"
    "$SING" pull "$BCF_IMG.tmp" "$BCF_IMG_URI" || { echo "  image pull failed"; rm -f "$BCF_IMG.tmp"; return 1; }
    mv "$BCF_IMG.tmp" "$BCF_IMG"
  fi
  echo "  image: $BCF_IMG ($(hnscc_bcftools --version | head -1))"

  if [ "$1" = install ]; then
    # release: CLINVAR_RELEASE=YYYYMMDD pins one; otherwise the newest weekly release on the NCBI site
    local rel=${CLINVAR_RELEASE:-}
    if [ -z "$rel" ]; then
      rel=$(curl -fsSL -m 120 "$CLINVAR_URL/" | grep -o 'clinvar_[0-9]\{8\}\.vcf\.gz"' | grep -o '[0-9]\{8\}' | sort -u | tail -1) || true
      [ -n "$rel" ] || { echo "  could not list $CLINVAR_URL/ (network?)"; return 1; }
    fi
    local out=$CLINVAR_DIR/clinvar_${rel}.GRCh38.chr.vcf.gz
    mkdir -p "$CLINVAR_DIR"
    if [ -s "$out" ] && [ -s "$out.tbi" ]; then
      echo "  release $rel already built: $out"
    else
      local tmp=$CLINVAR_DIR/tmp_$rel raw u base
      rm -rf "$tmp"; mkdir -p "$tmp"; raw=$tmp/clinvar_$rel.vcf.gz
      # current releases sit in the top folder; older ones move to weekly/ and then archive_2.0/<year>/
      for base in "$CLINVAR_URL" "$CLINVAR_URL/weekly" "$CLINVAR_URL/archive_2.0/${rel:0:4}"; do
        u=$base/clinvar_$rel.vcf.gz
        if curl -fsSL -m 3600 --retry 3 "$u.md5" -o "$raw.md5" 2>/dev/null; then
          echo "  downloading $u"
          curl -fsSL -m 3600 --retry 3 "$u" -o "$raw" || { echo "  download failed"; rm -rf "$tmp"; return 1; }
          break
        fi
      done
      [ -s "$raw" ] || { echo "  release $rel not found under $CLINVAR_URL (set CLINVAR_RELEASE=YYYYMMDD)"; rm -rf "$tmp"; return 1; }
      local want got
      want=$(awk '{ print $1; exit }' "$raw.md5"); got=$(md5sum "$raw" | awk '{ print $1 }')
      [ "$want" = "$got" ] || { echo "  md5 mismatch ($got, NCBI says $want)"; rm -rf "$tmp"; return 1; }
      echo "  md5 ok ($got)"

      # ClinVar's header declares no contigs, and bcftools refuses to rename chromosomes it has not been told about,
      # so awk does it: contig lines (GATK names, lengths) go in before #CHROM, primary chromosomes are renamed,
      # records on other contigs are dropped and counted
      gzip -dc "$raw" | CV=$CLINVAR_CONTIGS awk -F'\t' -v OFS='\t' -v dropfile="$tmp/dropped.txt" '
          BEGIN { n = split(ENVIRON["CV"], l, "\n"); for (i = 1; i <= n; i++) { split(l[i], f, " "); to[f[1]] = f[2]; len[f[1]] = f[3]; ord[i] = f[1] } }
          /^##/ { print; next }
          /^#CHROM/ { for (i = 1; i <= n; i++) printf "##contig=<ID=%s,length=%s,assembly=GRCh38>\n", to[ord[i]], len[ord[i]]; print; next }
          ($1 in to) { $1 = to[$1]; print; next }
          { drop++ }
          END { print drop + 0 > dropfile }' |
        hnscc_bcftools view -Oz -o "$tmp/out.vcf.gz" || { echo "  conversion failed"; rm -rf "$tmp"; return 1; }
      hnscc_bcftools index -f -t "$tmp/out.vcf.gz" || { echo "  indexing failed"; rm -rf "$tmp"; return 1; }

      # every record inside its chromosome (a wrong build would overrun), and the counts for version.txt
      local n_raw n_out stats
      stats=$(hnscc_bcftools query -f '%CHROM\t%POS\n' "$tmp/out.vcf.gz" | CV=$CLINVAR_CONTIGS awk '
        BEGIN { n = split(ENVIRON["CV"], l, "\n"); for (i = 1; i <= n; i++) { split(l[i], f, " "); len[f[2]] = f[3] } }
        { t++; if ($2 > len[$1]) bad++ }
        END { print t + 0, bad + 0 }')
      n_out=${stats% *}; n_raw=$((n_out + $(cat "$tmp/dropped.txt")))
      [ "${stats#* }" = 0 ] || { echo "  ${stats#* } records lie beyond their chromosome end: not GRCh38?"; rm -rf "$tmp"; return 1; }
      clinvar_spot_check "$tmp/out.vcf.gz" || { rm -rf "$tmp"; return 1; }

      mv "$tmp/out.vcf.gz" "$out"; mv "$tmp/out.vcf.gz.tbi" "$out.tbi"
      {
        echo "release   $rel"
        echo "source    $u"
        echo "md5       $got (raw file, as published by NCBI)"
        echo "built     $(date -Iseconds) on $(hostname), $(hnscc_bcftools --version | head -1)"
        echo "records   $n_out kept of $n_raw ($((n_raw - n_out)) on non-primary contigs dropped)"
        echo "contigs   1-22,X,Y,MT renamed to chr1-22,chrX,chrY,chrM (GATK.GRCh38 names)"
        echo "file      $(basename "$out")"
      } > "$CLINVAR_DIR/clinvar_${rel}.version.txt"
      rm -rf "$tmp"
      echo "  built $out ($n_out records)"
    fi
    ln -sfn "$(basename "$out")" "$CLINVAR_VCF"
    ln -sfn "$(basename "$out").tbi" "$CLINVAR_VCF.tbi"
    ln -sfn "clinvar_${rel}.version.txt" "$CLINVAR_DIR/version.txt"
  fi

  [ -s "$CLINVAR_VCF" ] && [ -s "$CLINVAR_VCF.tbi" ] || { echo "  MISSING $CLINVAR_VCF (+ .tbi)"; return 1; }
  [ "$CLINVAR_VCF.tbi" -nt "$CLINVAR_VCF" ] || { echo "  index older than $CLINVAR_VCF"; return 1; }   # -nt follows the links
  echo "  ClinVar: $CLINVAR_VCF -> $(readlink "$CLINVAR_VCF")"
  sed 's/^/    /' "$CLINVAR_DIR/version.txt" 2>/dev/null || echo "  (no version.txt)"
  clinvar_spot_check "$CLINVAR_VCF"
}

MSI_PRIMARY='^chr([0-9]+|X|Y)$'   # sites kept: chr1-22, X, Y (sarek's WGS calling regions cover only these)

msi_list_check() {  # $1 = list: right header, GRCh38 names on every site, every primary chromosome present, plenty of sites
  awk -F'\t' -v re="$MSI_PRIMARY" -v min="${MSI_MIN_SITES:-1000000}" '
    NR == 1 { for (i = 1; i <= NF; i++) h[$i] = 1   # msisensor-pro 1.3 format (repeat_times, flank bases, threshold, ...)
              if ($1 != "chromosome" || $2 != "location" || !("repeat_times" in h) || !("left_flank_bases" in h) || !("right_flank_bases" in h)) {
                print "  bad header: " $0; bad = 1; exit }
              next }
    { n++; seen[$1] = 1; if ($1 !~ re) { print "  site on a non-primary or non-GRCh38 chromosome: " $1; bad = 1; exit } }
    END {
      if (bad) exit 1
      for (i = 1; i <= 24; i++) { c = (i <= 22 ? "chr" i : (i == 23 ? "chrX" : "chrY")); if (!(c in seen)) { print "  no sites on " c; exit 1 } }
      if (n < min) { print "  only " n " sites (expected well over a million for GRCh38)"; exit 1 }
      printf "  %d sites on chr1-22, X, Y\n", n
    }' "$1"
}

module_msisensorpro() {  # $1 = install | check
  [ -n "$SING" ] || { echo "  neither singularity nor apptainer found"; return 1; }
  if [ ! -s "$MSI_IMG" ]; then
    [ "$1" = check ] && { echo "  MISSING image $MSI_IMG"; return 1; }
    mkdir -p "$(dirname "$MSI_IMG")"
    # sarek already pulled this exact image into its cache; copy it from there if it is still on scratch
    local cached="/scratch/alpine/$USER/depot.galaxyproject.org-singularity-msisensor-pro%3A1.3.0--hfef96ef_0.img"
    if [ -s "$cached" ]; then
      echo "  copying sarek's cached image $cached"; cp "$cached" "$MSI_IMG.tmp"
    else
      echo "  downloading $MSI_IMG_URI"
      curl -fsSL -m 3600 --retry 3 "$MSI_IMG_URI" -o "$MSI_IMG.tmp" || { echo "  image download failed"; rm -f "$MSI_IMG.tmp"; return 1; }
    fi
    mv "$MSI_IMG.tmp" "$MSI_IMG"
  fi
  local ver
  ver=$(hnscc_msisensorpro 2>&1 | sed -nE 's/.*Version:[[:space:]]*v?([0-9.]+).*/\1/p' | head -1)
  echo "  image: $MSI_IMG (msisensor-pro ${ver:-?})"

  if [ "$1" = install ]; then
    if [ ! -s "$REF_FASTA" ]; then
      mkdir -p "$(dirname "$REF_FASTA")"
      if [ -n "${REF_FASTA_SRC:-}" ]; then   # e.g. the copy sarek staged in its work dir (same file, no download)
        echo "  copying $REF_FASTA_SRC"; cp -L "$REF_FASTA_SRC" "$REF_FASTA.tmp" || { rm -f "$REF_FASTA.tmp"; return 1; }
      else
        echo "  downloading $REF_FASTA_URL (~3.2 GB)"
        curl -fsSL -m 7200 --retry 3 "$REF_FASTA_URL" -o "$REF_FASTA.tmp" || { echo "  FASTA download failed"; rm -f "$REF_FASTA.tmp"; return 1; }
      fi
      mv "$REF_FASTA.tmp" "$REF_FASTA"
    fi
    if [ ! -s "$MSI_SCAN" ]; then
      local d; d=$(dirname "$MSI_SCAN"); mkdir -p "$d"
      echo "  scanning $REF_FASTA for microsatellites (about an hour)"
      hnscc_msisensorpro scan -d "$REF_FASTA" -o "$d/scan_all.tmp" > "$d/scan.log" 2>&1 \
        || { echo "  msisensor-pro scan failed; last lines of $d/scan.log:"; tail -5 "$d/scan.log"; rm -f "$d/scan_all.tmp"; return 1; }
      # keep chr1-22, X, Y (drops alt, decoy, HLA and unplaced contigs; sarek's -e regions exclude them anyway)
      awk -F'\t' -v re="$MSI_PRIMARY" 'NR == 1 || $1 ~ re' "$d/scan_all.tmp" > "$MSI_SCAN.tmp"
      msi_list_check "$MSI_SCAN.tmp" || { rm -f "$MSI_SCAN.tmp"; return 1; }
      mv "$MSI_SCAN.tmp" "$MSI_SCAN"; rm -f "$d/scan_all.tmp"
      {
        echo "reference $REF_FASTA"
        echo "          (from ${REF_FASTA_SRC:-$REF_FASTA_URL}), $(stat -c %s "$REF_FASTA" 2>/dev/null || wc -c < "$REF_FASTA") bytes"
        echo "tool      msisensor-pro ${ver:-?} scan, default settings ($MSI_IMG)"
        echo "kept      sites on chr1-22, X, Y"
        echo "built     $(date -Iseconds) on $(hostname)"
      } > "$d/version.txt"
    fi
  fi
  need "$REF_FASTA" "$MSI_SCAN" || return 1
  echo "  list: $MSI_SCAN"
  msi_list_check "$MSI_SCAN"
}

# ================================================================= files-only check (login nodes have no apptainer)
# Used for MODE=check where no container runtime exists: confirms the files each module made are present,
# without running anything inside a container. A full check (tests included) needs a compute node.
need() { local f; for f; do [ -e "$f" ] || { echo "  MISSING $f"; return 1; }; done; }
files_r_env()   { need "$R_IMG" "$R_PROFILE" "$R_LIB" && echo "  image, R profile and R library present"; }
files_oncokb()  { need "$PY_IMG" "$ONCOKB_ANNOTATOR/MafAnnotator.py" "$ONCOKB_PYLIB" "$ONCOKB_TOKEN_FILE" &&
                  echo "  image, annotator, Python packages and token file present"; }
files_msisensorpro() { need "$MSI_IMG" "$REF_FASTA" "$MSI_SCAN" && echo "  image, reference and list present: $MSI_SCAN"; }
files_clinvar() {
  need "$BCF_IMG" "$CLINVAR_VCF" "$CLINVAR_VCF.tbi" "$CLINVAR_DIR/version.txt" || return 1
  [ "$CLINVAR_VCF.tbi" -nt "$CLINVAR_VCF" ] || { echo "  index older than $CLINVAR_VCF"; return 1; }
  echo "  ClinVar: $CLINVAR_VCF -> $(readlink "$CLINVAR_VCF")"; sed 's/^/    /' "$CLINVAR_DIR/version.txt"
}

# ================================================================= run
if [ "$MODULES" = all ]; then SELECTED=("${ALL_MODULES[@]}"); else IFS=, read -r -a SELECTED <<< "$MODULES"; fi
RESULT=()   # same order as SELECTED
for m in "${SELECTED[@]}"; do
  declare -F "module_$m" >/dev/null || { echo "ERROR: unknown module '$m' (known: ${ALL_MODULES[*]})"; exit 1; }
done
for i in "${!SELECTED[@]}"; do
  m=${SELECTED[$i]}
  echo; echo "=== $m ==="
  action=$MODE
  if [ "$MODE" = install ] && [ -f "$STATUS_DIR/$m.ok" ] && [ "$FORCE" != 1 ]; then
    echo "  marked complete $(cat "$STATUS_DIR/$m.ok"); checking only (FORCE=1 to redo)"
    action=check
  fi
  if [ "$action" = check ] && [ -z "$SING" ]; then
    [ -f "$STATUS_DIR/$m.ok" ] && echo "  marked complete $(cat "$STATUS_DIR/$m.ok")" || echo "  not marked complete"
    if [ -f "$STATUS_DIR/$m.ok" ] && "files_$m"; then
      RESULT[$i]="ok (files only; no apptainer here, tests not run)"
    else
      RESULT[$i]=FAILED
    fi
    continue
  fi
  if "module_$m" "$action"; then
    RESULT[$i]=ok
    [ "$MODE" = install ] && date -Iseconds > "$STATUS_DIR/$m.ok"
  else
    RESULT[$i]=FAILED
    [ "$MODE" = install ] && rm -f "$STATUS_DIR/$m.ok"
  fi
done

echo; echo "=== summary ($MODE) ==="
rc=0
for i in "${!SELECTED[@]}"; do
  printf '  %-14s %s\n' "${SELECTED[$i]}" "${RESULT[$i]}"
  case "${RESULT[$i]}" in ok*) ;; *) rc=1 ;; esac
done
[ -n "$SING" ] || [ "$MODE" != check ] ||
  echo "  (no apptainer on $(hostname): for the full check with tests, run it on a compute node, e.g. inside acompile)"
exit $rc
