#!/usr/bin/env Rscript
# HRD prediction with CHORD (Nguyen et al. 2020, Nat Commun; Hartwig Medical Foundation) for tumor/normal WGS.
# Runs locally on the bundle made by wgs_figures/figure_inputs.sbatch (same inputs as wgs_figures.R):
#   snv/<pair>.tsv   consensus SNVs/indels: chrom pos ref alt CSQ AD...
#   sv/<pair>.tsv    Manta somatic PASS SVs: chrom pos id alt svtype end mateid svlen somaticscore PR/SR...
#   pairs.tsv        pair, patient, tumor, normal
#
#   Rscript chord_hrd.R inputs=batch1_final_figure_inputs out=chord_batch1_final
#
# Arguments (key=value):
#   inputs=      unpacked figure-inputs bundle                                                   [required]
#   out=         output folder                                                                   [chord]
#   bootstrap=   TRUE/FALSE: bootstrap the prediction for 5/50/95% quantiles of p_hrd            [TRUE]
#   min_indel=   CHORD's minimum indel count for a callable result                               [100]
#   min_sv=      CHORD's minimum SV count for a callable result                                  [30]
#                Both are CHORD's defaults. Lowering them is not validated by the CHORD authors; if you
#                do, the output is labelled so the numbers are not mistaken for standard CHORD calls.
#
# Needs: CHORD + mutSigExtractor (remotes::install_github("UMCUGenetics/mutSigExtractor"),
#        remotes::install_github("UMCUGenetics/CHORD")), randomForest, BSgenome.Hsapiens.UCSC.hg38, data.table.
#
# How the inputs are turned into CHORD features:
#   SNVs     ref and alt both 1 bp. MNVs (consensus keeps Mutect2's MNV records) are left out: CHORD's SNV
#            features are 6 substitution types and MNVs are not part of them.
#   Indels   ref and alt lengths differ. Multi-allelic records are not expected (consensus output is split).
#   SVs      built here rather than with CHORD's own Manta parser, which (v2.3) takes SVLEN as is (Manta's
#            deletion lengths are negative, so every deletion falls outside the length bins) and counts both
#            breakends of every translocation. Here:
#              DEL / DUP           Manta SVTYPE, length = |SVLEN| (or END - POS)
#              INS                 dropped (not a CHORD feature)
#              BND, other chrom.   TRA, counted once per breakend pair
#              BND, same chrom.    sarek's Manta does not convert inversions, so inversions (and some
#                                  deletions/duplications) arrive as breakend pairs. Classified from the
#                                  breakend with the lower position (VCF 4.x ALT notation, p = mate position):
#                                    t[p[  -> DEL   ]p]t -> DUP   t]p] or [p[t -> INV;  length = p - pos
#   Only chr1-22, X, Y are used.
#
# Outputs:
#   out/chord_predictions.tsv   one row per tumor: patient, p_hrd, hr_status, hrd_type, p_BRCA1, p_BRCA2,
#                               CHORD's remarks, bootstrap quantiles, input counts, thresholds used
#   out/chord_contexts.tsv      the feature counts CHORD saw (SNV, indel and SV contexts) per tumor
#   out/chord_sv_classes.tsv    SV counts per tumor by class, before and after the breakend classification
#
# Caveats: CHORD was trained on Hartwig WGS (~100x tumor / ~40x normal) with its own callers (SAGE/GRIDSS);
# here it gets ~20x data, Mutect2∩Strelka2 indels and Manta SVs, so low indel/SV sensitivity can push
# p_hrd down. Treat calls as exploratory and read them next to SBS3 exposure.

suppressPackageStartupMessages({
  library(data.table)
  library(CHORD)
  library(BSgenome.Hsapiens.UCSC.hg38)
})
options(warn = 1)

# ---------------------------------------------------------------- arguments
args <- commandArgs(trailingOnly = TRUE)
opt <- list(out = "chord", bootstrap = "TRUE", min_indel = "100", min_sv = "30")
for (a in args) {
  kv <- strsplit(a, "=", fixed = TRUE)[[1]]
  if (length(kv) < 2) stop("arguments are key=value, got: ", a)
  opt[[kv[1]]] <- paste(kv[-1], collapse = "=")
}
if (is.null(opt$inputs)) stop("inputs= is required (unpacked figure-inputs bundle)")
IN <- opt$inputs; OUT <- opt$out
BOOT <- as.logical(opt$bootstrap)
MIN_INDEL <- as.integer(opt$min_indel); MIN_SV <- as.integer(opt$min_sv)
NONSTANDARD <- MIN_INDEL != 100L || MIN_SV != 30L
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
CHROMS <- paste0("chr", c(1:22, "X", "Y"))

pairs <- fread(file.path(IN, "pairs.tsv"))
stopifnot(all(c("pair", "patient") %in% names(pairs)))

# ---------------------------------------------------------------- SNVs / indels
read_small <- function(pair) {
  f <- file.path(IN, "snv", paste0(pair, ".tsv"))
  if (!file.exists(f) || file.size(f) == 0) return(data.table(chrom = character(), pos = integer(), ref = character(), alt = character()))
  d <- fread(f, header = FALSE, sep = "\t", select = 1:4, col.names = c("chrom", "pos", "ref", "alt"),
             colClasses = list(character = c(1, 3, 4), integer = 2))
  if (any(grepl(",", d$alt))) stop(pair, ": multi-allelic records in snv/ (expected split consensus output)")
  d[chrom %in% CHROMS]
}

# ---------------------------------------------------------------- SVs
# returns data.frame(sv_type, sv_len) in CHORD's df.sv format, plus class counts
read_sv <- function(pair) {
  f <- file.path(IN, "sv", paste0(pair, ".tsv"))
  empty <- list(df = data.frame(sv_type = character(), sv_len = numeric()), counts = data.table())
  if (!file.exists(f) || file.size(f) == 0) return(empty)
  d <- fread(f, header = FALSE, sep = "\t", select = 1:8, quote = "",
             col.names = c("chrom", "pos", "id", "alt", "svtype", "end", "mateid", "svlen"),
             colClasses = list(character = c(1, 3, 4, 5, 6, 7, 8), integer = 2))
  d <- d[chrom %in% CHROMS]
  raw <- d[, .N, by = .(class = svtype)]

  # simple types
  simple <- d[svtype %in% c("DEL", "DUP")]
  simple[, len := abs(suppressWarnings(as.numeric(svlen)))]
  simple[is.na(len), len := abs(as.numeric(end) - pos)]
  simple <- simple[, .(sv_type = svtype, sv_len = len, class = svtype)]

  # breakends: parse mate chrom/pos and the bracket pattern from ALT
  b <- d[svtype == "BND"]
  if (nrow(b)) {
    m <- regmatches(b$alt, regexec("([\\[\\]])([^\\[\\]]+):([0-9]+)([\\[\\]])", b$alt, perl = TRUE))
    ok <- lengths(m) == 5
    if (any(!ok)) warning(pair, ": ", sum(!ok), " BND records with unparsable ALT dropped")
    b <- b[ok]; m <- m[ok]
    b[, `:=`(mchrom = vapply(m, `[`, "", 3), mpos = as.integer(vapply(m, `[`, "", 4)),
             bracket = vapply(m, `[`, "", 2))]
    # ALT starts with the bracket -> "]p]t" / "[p[t"; ends with it -> "t[p[" / "t]p]"
    b[, lead := startsWith(alt, "[") | startsWith(alt, "]")]
    b[, form := fifelse(!lead & bracket == "[", "t[p[",
                fifelse(lead & bracket == "]", "]p]t",
                fifelse(!lead & bracket == "]", "t]p]", "[p[t")))]
    # keep one breakend per pair: the lower (chrom, pos); keep unpaired breakends as they are
    rank_chr <- function(x) match(x, CHROMS)
    b[, lower := rank_chr(chrom) < rank_chr(mchrom) | (chrom == mchrom & pos <= mpos)]
    b[, paired := mateid %in% d$id]
    b <- b[lower | !paired]
    b[chrom != mchrom, `:=`(class = "TRA", sv_type = "TRA", sv_len = NA_real_)]
    b[chrom == mchrom, `:=`(sv_len = abs(as.numeric(mpos - pos)),
                            sv_type = fcase(form == "t[p[", "DEL", form == "]p]t", "DUP", default = "INV"))]
    b[chrom == mchrom, class := paste0("BND->", sv_type)]
    bnd <- b[, .(sv_type, sv_len, class)]
  } else bnd <- data.table(sv_type = character(), sv_len = numeric(), class = character())

  all <- rbind(simple, bnd)
  counts <- rbind(raw[, .(stage = "manta_records", class, N)],
                  all[, .N, by = class][, .(stage = "chord_input", class, N)])
  list(df = as.data.frame(all[, .(sv_type, sv_len)]), counts = counts)
}

# ---------------------------------------------------------------- per tumor
ctx_list <- list(); info <- list(); svc <- list()
for (i in seq_len(nrow(pairs))) {
  P <- pairs$pair[i]; PT <- pairs$patient[i]
  sm <- read_small(P)
  snv <- sm[nchar(ref) == 1 & nchar(alt) == 1]
  ind <- sm[nchar(ref) != nchar(alt)]
  n_mnv <- nrow(sm) - nrow(snv) - nrow(ind)
  sv <- read_sv(P)
  message(sprintf("%s: %d SNV, %d indel (%d MNV left out), %d SV", PT, nrow(snv), nrow(ind), n_mnv, nrow(sv$df)))

  ctx <- extractSigsChord(df.snv = as.data.frame(snv), df.indel = as.data.frame(ind), df.sv = sv$df,
                          sample.name = PT, sv.caller = "manta", ref.genome = BSgenome.Hsapiens.UCSC.hg38)
  ctx_list[[PT]] <- ctx
  info[[PT]] <- data.table(patient = PT, pair = P, n_snv = nrow(snv), n_indel = nrow(ind), n_mnv_excluded = n_mnv,
                           n_sv = nrow(sv$df), n_tra = sum(sv$df$sv_type == "TRA"))
  if (nrow(sv$counts)) svc[[PT]] <- cbind(patient = PT, sv$counts)
}
contexts <- do.call(rbind, ctx_list)

# ---------------------------------------------------------------- predict
pred <- chordPredict(contexts, min.indel.load = MIN_INDEL, min.sv.load = MIN_SV,
                     do.bootstrap = BOOT, verbose = FALSE)
pred <- as.data.table(pred)
setnames(pred, "sample", "patient")
res <- merge(rbindlist(info), pred, by = "patient", all = TRUE)
res[, `:=`(min_indel_used = MIN_INDEL, min_sv_used = MIN_SV,
           thresholds = fifelse(NONSTANDARD, "NON-STANDARD (lowered below CHORD defaults)", "CHORD defaults"))]
setcolorder(res, c("patient", "p_hrd", "hr_status", "hrd_type"))

fwrite(res, file.path(OUT, "chord_predictions.tsv"), sep = "\t")
fwrite(data.table(patient = rownames(contexts), contexts), file.path(OUT, "chord_contexts.tsv"), sep = "\t")
if (length(svc)) fwrite(rbindlist(svc), file.path(OUT, "chord_sv_classes.tsv"), sep = "\t")

message("\nhr_status: ", paste(names(table(res$hr_status)), table(res$hr_status), sep = " = ", collapse = ", "))
if (NONSTANDARD) message("NOTE: thresholds lowered below CHORD defaults; calls are labelled NON-STANDARD.")
message("Wrote ", OUT, "/chord_predictions.tsv")
