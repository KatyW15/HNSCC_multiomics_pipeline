# shellcheck shell=bash
# Shared software settings for the HNSCC post-sarek steps on Alpine. Sourced (not run) by Alpine_setup_postSarek.sh and by
# every sbatch script that runs R, so all steps use the same container and R library:
#
#   source ../Alpine_setup_postSarek/hnscc_env.sh
#   hnscc_require_setup r_env [module...]   # stops with a message if those setup modules are not complete
#   hnscc_R script.R key=value ...      # Rscript inside the R container, with the project R library first
#   hnscc_py script.py ...              # python3 inside the Python container, with the oncokb-annotator deps
#
# Everything can be overridden by setting the variable before sourcing.

HNSCC_SW=${HNSCC_SW:-/projects/$USER/software/hnscc}

# R: Bioconductor 3.22 / R 4.5 (same versions as the local test runs). Extra packages go into R_LIB, outside the
# image, so the image never has to be rebuilt (Alpine users can pull images but not build them).
R_IMG_URI=${R_IMG_URI:-docker://bioconductor/bioconductor_docker:RELEASE_3_22}
R_IMG=${R_IMG:-$HNSCC_SW/containers/bioconductor_RELEASE_3_22.sif}
R_LIB=${R_LIB:-$HNSCC_SW/R_lib/bioc_3.22}
R_PROFILE=${R_PROFILE:-$HNSCC_SW/R_lib/Rprofile_bioc_3.22}

# Python 3.12 for MSK's oncokb-annotator (pinned commit = release v4.1.0). Its Python packages go into ONCOKB_PYLIB.
# The OncoKB API token stays in ONCOKB_TOKEN_FILE (chmod 600), never in a script or on a command line.
PY_IMG_URI=${PY_IMG_URI:-docker://python:3.12-slim}
PY_IMG=${PY_IMG:-$HNSCC_SW/containers/python_3.12-slim.sif}
ONCOKB_SHA=${ONCOKB_SHA:-77521cd2fc568422d87d84b73c24ca65b670a8e4}
ONCOKB_DIR=${ONCOKB_DIR:-$HNSCC_SW/oncokb}
ONCOKB_ANNOTATOR=${ONCOKB_ANNOTATOR:-$ONCOKB_DIR/oncokb-annotator-$ONCOKB_SHA}
ONCOKB_PYLIB=${ONCOKB_PYLIB:-$ONCOKB_DIR/pylib}
ONCOKB_TOKEN_FILE=${ONCOKB_TOKEN_FILE:-$HOME/.oncokb_token}

# bcftools 1.22 (StaPH-B image on Docker Hub; compute nodes reach Docker Hub, tested 2026-12-08).
BCF_IMG_URI=${BCF_IMG_URI:-docker://staphb/bcftools:1.22}
BCF_IMG=${BCF_IMG:-$HNSCC_SW/containers/bcftools_1.22.sif}

# ClinVar GRCh38 VCF from NCBI (reachable from compute nodes; EBI is not), with chromosome names changed to the
# GATK.GRCh38 style (1 -> chr1, MT -> chrM). CLINVAR_VCF is a link to the dated release the setup module made;
# CLINVAR_DIR/version.txt says which release that is. For VEP: --custom file=$CLINVAR_VCF,short_name=ClinVar,
# format=vcf,type=exact,coords=0,fields=CLNSIG%CLNREVSTAT%CLNDN  (or bcftools annotate -a $CLINVAR_VCF).
CLINVAR_DIR=${CLINVAR_DIR:-$HNSCC_SW/clinvar}
CLINVAR_VCF=${CLINVAR_VCF:-$CLINVAR_DIR/clinvar_GRCh38.chr.vcf.gz}

# The GATK.GRCh38 reference FASTA sarek uses (--genome GATK.GRCh38 -> iGenomes), kept in /projects.
REF_FASTA_URL=${REF_FASTA_URL:-https://ngi-igenomes.s3.amazonaws.com/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta}
REF_FASTA=${REF_FASTA:-$HNSCC_SW/reference/GATK.GRCh38/Homo_sapiens_assembly38.fasta}

# MSIsensor-pro microsatellite list. The one iGenomes ships for GATK.GRCh38 is built on GRCh37 (chromosomes 1, 2 ..,
# GL000191.1; seen 2026-12-09: 0 sites loaded, run aborted), so this list is built from REF_FASTA with the same
# msisensor-pro version sarek 3.9.0 uses, and passed to sarek with --msisensorpro_scan.
MSI_IMG_URI=${MSI_IMG_URI:-https://depot.galaxyproject.org/singularity/msisensor-pro:1.3.0--hfef96ef_0}
MSI_IMG=${MSI_IMG:-$HNSCC_SW/containers/msisensor-pro_1.3.0.sif}
MSI_SCAN=${MSI_SCAN:-$HNSCC_SW/msisensorpro/GATK.GRCh38.msisensorpro_scan.list}

# Image cache and temp files on scratch: home has a small quota.
export SINGULARITY_CACHEDIR=${SINGULARITY_CACHEDIR:-/scratch/alpine/$USER/.singularity/cache}
export SINGULARITY_TMPDIR=${SINGULARITY_TMPDIR:-/scratch/alpine/$USER/.singularity/tmp}
export APPTAINER_CACHEDIR=$SINGULARITY_CACHEDIR APPTAINER_TMPDIR=$SINGULARITY_TMPDIR

# Container runtime: singularity or apptainer, loading a module if neither is on PATH.
if ! command -v singularity >/dev/null 2>&1 && ! command -v apptainer >/dev/null 2>&1; then
  set +u; module load singularity >/dev/null 2>&1 || module load apptainer >/dev/null 2>&1 || true; set -u
fi
SING=$(command -v singularity 2>/dev/null || command -v apptainer 2>/dev/null || true)

# Bind /projects and /scratch (and the real path behind the scratch link), plus HNSCC_EXTRA_BINDS (space-separated).
HNSCC_BINDS=(-B "/projects/$USER" -B "/scratch/alpine/$USER")
_hnscc_real=$(readlink -f "/scratch/alpine/$USER" 2>/dev/null || true)
[ -n "$_hnscc_real" ] && [ "$_hnscc_real" != "/scratch/alpine/$USER" ] && HNSCC_BINDS+=(-B "$_hnscc_real")
for _b in ${HNSCC_EXTRA_BINDS:-}; do HNSCC_BINDS+=(-B "$_b"); done
unset _hnscc_real _b

hnscc_R() {  # Rscript in the R container. --cleanenv keeps Alpine's shell functions (e.g. `which`) out of it.
  [ -n "$SING" ] || { echo "ERROR: neither singularity nor apptainer found" >&2; return 1; }
  SINGULARITYENV_R_LIBS="$R_LIB" APPTAINERENV_R_LIBS="$R_LIB" \
  SINGULARITYENV_R_LIBS_USER="$R_LIB" APPTAINERENV_R_LIBS_USER="$R_LIB" \
  SINGULARITYENV_R_PROFILE_USER="$R_PROFILE" APPTAINERENV_R_PROFILE_USER="$R_PROFILE" \
  SINGULARITYENV_HNSCC_R_LIB="$R_LIB" APPTAINERENV_HNSCC_R_LIB="$R_LIB" \
    "$SING" exec --cleanenv "${HNSCC_BINDS[@]}" "$R_IMG" Rscript "$@"
}

hnscc_py() {  # python3 in the Python container (home is mounted by default, so ~/.oncokb_token is readable)
  [ -n "$SING" ] || { echo "ERROR: neither singularity nor apptainer found" >&2; return 1; }
  SINGULARITYENV_PYTHONPATH="$ONCOKB_PYLIB" APPTAINERENV_PYTHONPATH="$ONCOKB_PYLIB" \
  SINGULARITYENV_PYTHONNOUSERSITE=1 APPTAINERENV_PYTHONNOUSERSITE=1 \
    "$SING" exec --cleanenv "${HNSCC_BINDS[@]}" "$PY_IMG" python3 "$@"
}

hnscc_msisensorpro() {  # msisensor-pro in its container
  [ -n "$SING" ] || { echo "ERROR: neither singularity nor apptainer found" >&2; return 1; }
  "$SING" exec --cleanenv "${HNSCC_BINDS[@]}" "$MSI_IMG" msisensor-pro "$@"
}

hnscc_bcftools() {  # bcftools in its container
  [ -n "$SING" ] || { echo "ERROR: neither singularity nor apptainer found" >&2; return 1; }
  "$SING" exec --cleanenv "${HNSCC_BINDS[@]}" "$BCF_IMG" bcftools "$@"
}

hnscc_require_setup() {  # args: setup modules this step needs (see Alpine_setup_postSarek.sh)
  local m missing=()
  for m in "$@"; do [ -f "$HNSCC_SW/setup_status/$m.ok" ] || missing+=("$m"); done
  if [ ${#missing[@]} -gt 0 ]; then
    echo "ERROR: setup module(s) not complete: ${missing[*]} (no marker in $HNSCC_SW/setup_status/)." >&2
    echo "       Run: sbatch Alpine_setup_postSarek/Alpine_setup_postSarek.sh" >&2
    return 1
  fi
}
