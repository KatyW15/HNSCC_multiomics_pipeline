# ASCAT refit from sarek's published LogR/BAF files: tries several segmentation penalties and minimum ploidies,
# records how plausible each fit is, and (summary mode) suggests one fit per pair. Run by ascat_refit.sbatch
# inside sarek's own ASCAT container (ASCAT 3.2), so the only differences from sarek are the settings below.
#
# Why: sarek's default fit (penalty 70, ploidy 1.5-5.5) gave implausible solutions for most batch-1 pairs
# (batch1_tnfix): ploidy 1.6-1.9 with tens to hundreds of Mb at copy number 0, and in two male tumors the
# whole X at CN 0, which no viable cell can have. That is the low-ploidy solution: one-copy losses read as
# CN 0. At ~20x the per-SNP logR is noisy (tumour MAPD 0.30-0.49), and ASCAT's authors suggest a higher
# penalty for noisy data; a minimum ploidy rules out the half-ploidy solution.
#
#   Rscript ascat_refit.R mode=fit pair=<pair> indir=<sarek ascat/<pair> folder> out=<folder> gc=<file> rt=<file> sex=XX|XY
#       [penalties=70,150,300] [min_ploidy=1.5,1.9]
#   Rscript ascat_refit.R mode=summary out=<folder>
#
# fit: <out>/<pair>/<setting>/  segments.txt, purityploidy.txt, metrics.txt, sunrise/profile PNGs
#      <out>/<pair>/fits.tsv    one row per setting
# summary: <out>/ascat_refit_fits.tsv      every pair x setting
#          <out>/ascat_refit_selected.tsv  one row per pair: suggested setting (or none)
#          <out>/selected/<pair>.{segments,purityploidy}.txt   same layout as sarek's, for wgs_figures.R
# The pair name is used exactly as sarek wrote it; nothing is renamed.

args <- commandArgs(trailingOnly = TRUE)
opt <- list(penalties = "70,150,300", min_ploidy = "1.5,1.9", max_homdel_mb = "20", max_x_cn0_mb = "5")
for (a in args) { kv <- strsplit(a, "=", fixed = TRUE)[[1]]; opt[[kv[1]]] <- paste(kv[-1], collapse = "=") }
msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")

AUTO <- as.character(1:22)
seg_mb <- function(s, keep) sum((s$endpos - s$startpos + 1)[keep]) / 1e6
MAX_HOMDEL <- as.numeric(opt$max_homdel_mb); MAX_XCN0 <- as.numeric(opt$max_x_cn0_mb)

# plausibility, the same rules as wgs_figures.R plus the male-X check
judge <- function(failed, purity, homdel, xcn0, sex) {
  if (failed) return("failed")
  if (purity >= 0.99) return("no fit (purity 1)")
  if (homdel > MAX_HOMDEL) return(sprintf("implausible (%.0f Mb autosomal CN 0)", homdel))
  if (sex == "XY" && xcn0 > MAX_XCN0) return(sprintf("implausible (male, %.0f Mb of X at CN 0)", xcn0))
  "plausible"
}

if (opt$mode == "fit") {
  suppressPackageStartupMessages(library(ASCAT))
  for (k in c("pair", "indir", "out", "gc", "rt", "sex")) if (is.null(opt[[k]])) stop("missing ", k, "=")
  pair <- opt$pair; sex <- opt$sex
  pre <- file.path(opt$indir, pair)
  f <- paste0(pre, c(".tumour_tumourLogR.txt", ".tumour_tumourBAF.txt", ".tumour_normalLogR.txt", ".tumour_normalBAF.txt"))
  miss <- f[!file.exists(f)]; if (length(miss)) stop("missing sarek ASCAT input: ", paste(miss, collapse = ", "))
  pdir <- file.path(opt$out, pair); dir.create(pdir, recursive = TRUE, showWarnings = FALSE)

  # same calls as sarek's ASCAT module, up to segmentation
  msg(pair, sex, "loading")
  bc0 <- ascat.loadData(Tumor_LogR_file = f[1], Tumor_BAF_file = f[2], Germline_LogR_file = f[3], Germline_BAF_file = f[4],
                        genomeVersion = "hg38", gender = sex)
  bc0 <- ascat.correctLogR(bc0, GCcontentfile = opt$gc, replictimingfile = opt$rt)

  # sarek's own fit, for the reproduction check
  sk <- paste0(pre, ".purityploidy.txt")
  sarek <- if (file.exists(sk)) tryCatch(read.delim(sk), error = function(e) NULL) else NULL

  rows <- list()
  for (pen in as.numeric(strsplit(opt$penalties, ",")[[1]])) {
    msg("segmenting, penalty", pen)
    bc <- ascat.aspcf(bc0, penalty = pen, out.dir = NA, seed = 42)
    for (mp in as.numeric(strsplit(opt$min_ploidy, ",")[[1]])) {
      setting <- sprintf("pen%g_minploidy%.1f", pen, mp)
      d <- file.path(pdir, setting); dir.create(d, showWarnings = FALSE)
      res <- tryCatch(ascat.runAscat(bc, gamma = 1, min_ploidy = mp, img.dir = d),
                      error = function(e) { msg(setting, "runAscat error:", conditionMessage(e)); NULL })
      s <- if (!is.null(res)) res$segments else NULL
      failed <- is.null(s) || !nrow(s) || length(res$failedarrays) > 0 || is.na(res$purity[1])
      purity <- if (failed) NA else unname(res$purity[1]); ploidy <- if (failed) NA else unname(res$ploidy[1])
      gof <- if (failed || is.null(res$goodnessOfFit)) NA else unname(res$goodnessOfFit[1])
      homdel <- xcn0 <- loh <- nseg <- NA
      if (!failed) {
        s$chr <- sub("^chr", "", s$chr); cn <- s$nMajor + s$nMinor
        homdel <- seg_mb(s, s$chr %in% AUTO & cn == 0)
        xcn0 <- seg_mb(s, s$chr == "X" & cn == 0)
        loh <- seg_mb(s, s$chr %in% AUTO & s$nMinor == 0 & cn > 0) / seg_mb(s, s$chr %in% AUTO)
        nseg <- nrow(s)
        write.table(res$segments, file.path(d, "segments.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
        tryCatch(write.table(ascat.metrics(bc, res), file.path(d, "metrics.txt"), sep = "\t", quote = FALSE, row.names = FALSE),
                 error = function(e) msg(setting, "metrics failed:", conditionMessage(e)))
      }
      write.table(data.frame(AberrantCellFraction = ifelse(failed, 0, purity), Ploidy = ifelse(failed, 0, ploidy)),
                  file.path(d, "purityploidy.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
      verdict <- judge(failed, purity, homdel, xcn0, sex)
      msg(sprintf("%-22s purity %s ploidy %s  autosomal CN0 %s Mb  X CN0 %s Mb  -> %s", setting,
                  format(round(purity, 2)), format(round(ploidy, 2)), format(round(homdel, 1)), format(round(xcn0, 1)), verdict))
      rows[[setting]] <- data.frame(pair = pair, sex = sex, setting = setting, penalty = pen, min_ploidy = mp,
        purity = round(purity, 3), ploidy = round(ploidy, 3), goodness_of_fit = round(gof, 2),
        homdel_auto_mb = round(homdel, 1), x_cn0_mb = round(xcn0, 1), loh_frac = round(loh, 3), n_segs = nseg,
        verdict = verdict,
        sarek_purity = if (is.null(sarek)) NA else sarek[1, 1], sarek_ploidy = if (is.null(sarek)) NA else round(sarek[1, 2], 3))
    }
  }
  out <- do.call(rbind, rows)
  write.table(out, file.path(pdir, "fits.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  # pen 70 / min ploidy 1.5 is sarek's own setting: it should give sarek's answer
  ref <- out[out$penalty == 70 & out$min_ploidy == 1.5, ]
  if (nrow(ref) && !is.na(ref$sarek_ploidy) && !is.na(ref$ploidy))
    msg("reproduces sarek's fit:", isTRUE(abs(ref$ploidy - ref$sarek_ploidy) < 0.01 && abs(ref$purity - ref$sarek_purity) < 0.01))
  msg("done")

} else if (opt$mode == "summary") {
  fs <- Sys.glob(file.path(opt$out, "*", "fits.tsv"))
  if (!length(fs)) stop("no fits.tsv under ", opt$out)
  all <- do.call(rbind, lapply(fs, read.delim))
  write.table(all, file.path(opt$out, "ascat_refit_fits.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  # suggested fit: plausible, preferring no ploidy floor, then the lowest penalty (most resolution).
  # agree = plausible fits whose ploidy is within 0.3 of the suggested one (a stable answer scores high)
  sel <- do.call(rbind, lapply(split(all, all$pair), function(p) {
    ok <- p[p$verdict == "plausible", ]
    ok <- ok[order(ok$min_ploidy, ok$penalty), ]
    base <- p[p$penalty == 70 & p$min_ploidy == 1.5, ][1, ]
    if (!nrow(ok)) return(data.frame(pair = p$pair[1], sex = p$sex[1], setting = "none", purity = NA, ploidy = NA,
                                     n_plausible = 0, n_agree = 0, default_verdict = base$verdict))
    b <- ok[1, ]
    data.frame(pair = b$pair, sex = b$sex, setting = b$setting, purity = b$purity, ploidy = b$ploidy,
               n_plausible = nrow(ok), n_agree = sum(abs(ok$ploidy - b$ploidy) <= 0.3), default_verdict = base$verdict)
  }))
  write.table(sel, file.path(opt$out, "ascat_refit_selected.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  sd <- file.path(opt$out, "selected"); dir.create(sd, showWarnings = FALSE)
  unlink(Sys.glob(file.path(sd, "*")))
  for (i in which(sel$setting != "none")) {
    src <- file.path(opt$out, sel$pair[i], sel$setting[i])
    file.copy(file.path(src, "segments.txt"), file.path(sd, paste0(sel$pair[i], ".segments.txt")))
    file.copy(file.path(src, "purityploidy.txt"), file.path(sd, paste0(sel$pair[i], ".purityploidy.txt")))
  }
  msg(sprintf("pairs: %d; plausible with sarek's default: %d; plausible with some setting: %d",
              nrow(sel), sum(sel$default_verdict == "plausible"), sum(sel$setting != "none")))
  print(table(sel$setting), quote = FALSE)
  msg("selected fits copied to", sd)
} else stop("mode= must be fit or summary")
