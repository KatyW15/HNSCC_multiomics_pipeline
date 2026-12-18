# R packages for the HNSCC post-sarek steps. Run inside the R container by Alpine_setup_postSarek.sh (module r_env):
#   Rscript r_packages.R install    # install whatever is missing into $HNSCC_R_LIB (safe to rerun)
#   Rscript r_packages.R check      # load every package and print versions; exit 1 if any is missing
# Add a new feature's packages to the lists below, then rerun Alpine_setup_postSarek.sh with FORCE=1 (or MODULES=r_env,FORCE=1).

mode <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(mode) || !mode %in% c("install", "check")) stop("usage: Rscript r_packages.R install|check")
lib <- Sys.getenv("HNSCC_R_LIB")
if (lib == "") stop("HNSCC_R_LIB is not set (run through Alpine_setup_postSarek.sh / hnscc_R)")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))

# CRAN + Bioconductor, by the step that needs them
pkgs <- c(
  # CHORD (chord_hrd.R)
  "data.table", "randomForest", "remotes", "BSgenome.Hsapiens.UCSC.hg38",
  # cohort figures (wgs_figures.R)
  "ggplot2", "patchwork", "ggrepel", "scales", "ragg", "circlize", "GenomicRanges", "IRanges", "GenomeInfoDb",
  "GenomicFeatures", "Biostrings", "AnnotationDbi", "MutationalPatterns", "maftools",
  "TxDb.Hsapiens.UCSC.hg38.knownGene", "org.Hs.eg.db",
  # oncoprint (01) and CN heatmap (07c)
  "ComplexHeatmap",
  # final report workbook (wgs_report/build_report.R)
  "writexl"
)
# GitHub packages pinned to the commits tested locally (2026-12-01)
gh <- c(
  mutSigExtractor = "UMCUGenetics/mutSigExtractor@bbb48aedc10315907cbbb0fb75fd312e562632a8",
  CHORD           = "UMCUGenetics/CHORD@3f8bcbbd5a515ab0384840805cb995216c46d41a"
)

have <- function(p) requireNamespace(p, quietly = TRUE)
sha_ok <- function(p, ref) have(p) && identical(packageDescription(p)$RemoteSha, sub(".*@", "", ref))

if (mode == "install") {
  ncpu <- max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "2")))
  options(Ncpus = ncpu)
  if (!have("BiocManager")) install.packages("BiocManager", lib = lib)
  miss <- pkgs[!vapply(pkgs, have, logical(1))]
  message("Bioconductor ", BiocManager::version(), "; installing ", length(miss), " package(s): ",
          paste(miss, collapse = ", "))
  if (length(miss)) BiocManager::install(miss, lib = lib, update = FALSE, ask = FALSE, Ncpus = ncpu)
  for (p in names(gh)) {
    if (!sha_ok(p, gh[[p]])) {
      message("installing ", gh[[p]])
      remotes::install_github(gh[[p]], lib = lib, upgrade = "never", dependencies = TRUE)
    }
  }
}

# check (also run after install)
all_pkgs <- c(pkgs, names(gh))
res <- data.frame(package = all_pkgs, ok = vapply(all_pkgs, have, logical(1)), row.names = NULL)
res$version <- vapply(seq_len(nrow(res)), function(i)
  if (res$ok[i]) as.character(packageVersion(res$package[i])) else NA_character_, character(1))
res$library <- vapply(seq_len(nrow(res)), function(i)
  if (res$ok[i]) dirname(find.package(res$package[i])) else NA_character_, character(1))
for (p in names(gh)) if (!sha_ok(p, gh[[p]])) res$ok[res$package == p] <- FALSE
print(res, row.names = FALSE)
cat("R", R.version$major, ".", R.version$minor, " | Bioconductor ", as.character(BiocManager::version()),
    " | .libPaths(): ", paste(.libPaths(), collapse = " : "), "\n", sep = "")
write.table(res, file.path(lib, "installed_versions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (!all(res$ok)) {
  message("MISSING or wrong version: ", paste(res$package[!res$ok], collapse = ", "))
  quit(status = 1)
}
message("All ", nrow(res), " packages load.")
