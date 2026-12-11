#!/usr/bin/env Rscript
# Cohort figures for tumor/normal WGS (sarek + consensus calls). Runs locally on the bundle made by
# figure_inputs.sbatch; nothing here touches the CRAMs.
#
#   Rscript wgs_figures.R inputs=batch1_final_figure_inputs out=figures_batch1_final
#   Rscript wgs_figures.R inputs=... out=... hpv=hpv_results     # once the HPV analysis exists
#
# Arguments (key=value):
#   inputs=     unpacked bundle (pairs.tsv, snv/, sv/, ascat/, cnvkit/, csq_format.txt)          [required]
#   out=        output folder                                                                       [figures]
#   clinical=   CSV/TSV with patient_id (or patient) and hpv_status; default the master samplesheet
#   drivers=    driver gene list                                              [hnscc_drivers.tsv next to this script]
#   oncokb=     OncoKB output folder (oncokb/oncokb_post.R). When given, 01_oncoplot_drivers shows only driver events
#               (OncoKB oncogenic / likely oncogenic, or truncating in a driver-list TSG); without it, every
#               non-synonymous mutation and amp/homdel in a driver gene is shown, as at the 2026-11-19 meeting. optional
#   hpv=        folder with hpv_summary.tsv / hpv_integrations.tsv (hpv_detection.sbatch output); optional
#   hpv_min_copies=  WGS HPV+ call: tumor HPV copies per cell at or above this               [1.5]
#   hpv_driven_copies=  of those, "HPV+ (high)" at or above this, "HPV+ (low)" below it (needs RNA E6/E7 or purity
#               to confirm); under hpv_min_copies = "trace" (counted negative). Defaults from batch1_final
#               (2026-12-07): clinical HPV+ tumors 1.84-308 copies, clinical HPV- 0-0.99 -> 30/30 agree at 1.5 [5]
#   genome_mb=  whole-genome TMB denominator. auto: each pair's callable Mb from the bundle's callable_mb.tsv
#               (callable_mb.py: calling intervals with tumor >= 10x and normal >= 6x), or 2,900 Mb (all
#               calling intervals on chr1-22,X) when the bundle has none; a number: that fixed size for every tumor [auto]
#   exome_mb=   coding territory for coding TMB (comparable with exome studies)                    [38]
#   amp_ratio=  ASCAT total CN >= amp_ratio x ploidy counts as amplification                       [2]
#   formats=    pdf, png or pdf,png. PNGs go to out/png/ (200 dpi; multi-page figures as <name>_01.png ...) [pdf]
#   note=       text stamped in the bottom-left corner of every page, e.g. note="Preliminary: interim run"
#   cn=         cnvkit: CNVkit log2 for every tumor, so all tumors are on the same (not purity-corrected) scale;
#               clonality (10) is then skipped. auto: ASCAT where its fit passes the checks below, CNVkit
#               otherwise (mixes two scales; only for when ASCAT fits are trustworthy for most tumors)    [cnvkit]
#   max_homdel_mb= an ASCAT fit with more than this many Mb at total copy number 0 is rejected as implausible [20]
#   coverage=   coverage_qc output (folder or cds_pair_gene.tsv). Driver genes whose detection power in a tumor is
#               below power_min and that show no alteration there are drawn as "not assessable" (not wild type) in
#               01_oncoplot_drivers and the 07c mutation tracks; tables/driver_detectability.tsv. Only genes whose
#               driver-list alteration includes "mut" are masked (amplification-only genes come from CN). optional
#   power_min=  detection-power cutoff for coverage=                                                      [0.5]
#   lowsupport= low-support mutations (tp53_check output: folder or <batch>_tp53_low_support.tsv; columns patient,
#               gene, ...). Coding mutations the consensus misses but the reads support weakly (>= 2 tumor alt reads,
#               none in the normal). Drawn as their own "Low support" mark in 01_oncoplot_drivers and the 07c tracks;
#               never counted as altered, in TMB, signatures or any other figure; tables/low_support_mutations.tsv. optional
#   cn_k=       number of copy-number clusters in 07c_cn_heatmap_clustered. auto: the k (2-6) whose clusters are
#               most stable when 20% of tumors are left out (200 resamples), among k with no cluster smaller
#               than max(3, 10% of tumors); see tables/cn_k_selection.tsv. Or a number              [auto]
#
# Copy number: ASCAT (purity/ploidy corrected) when it produced a plausible fit, CNVkit log2 otherwise. Rejected:
# purity 0 (ASCAT failed), purity >= 0.99 (ASCAT's "no aberrations found"), and fits with more than max_homdel_mb
# of homozygous deletion (ploidy set too low, so every relative loss becomes CN 0). Fallback samples are marked * .
# Clonality needs a real ASCAT fit, so those samples are left out of the clonal/subclonal figures.
# The CN heatmap gives each 1 Mb bin the length-weighted log2 and the state covering most of the bin.
#
# Outputs: out/<NN>_<name>.pdf figures, out/tables/*.tsv (every number plotted), out/circos/<patient>.pdf

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
})
options(warn = 1)

# ---------------------------------------------------------------- arguments
args <- commandArgs(trailingOnly = TRUE)
script_dir <- tryCatch(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))),
                       error = function(e) ".")
opt <- list(out = "figures", drivers = file.path(script_dir, "hnscc_drivers.tsv"),
            clinical = file.path(script_dir, "../../../HNSCC_pipeline_build/master_samplesheet.csv"),
            hpv = "", oncokb = "", genome_mb = "auto", exome_mb = "38", amp_ratio = "2", formats = "pdf", note = "", cn = "cnvkit", max_homdel_mb = "20", cn_k = "auto", coverage = "", power_min = "0.5", lowsupport = "",
            hpv_min_copies = "1.5", hpv_driven_copies = "5")
for (a in args) { kv <- regmatches(a, regexpr("=", a), invert = TRUE)[[1]]; opt[[kv[1]]] <- kv[2] }
if (is.null(opt$inputs)) stop("usage: Rscript wgs_figures.R inputs=<bundle dir> [out=...] (see header)")
IN <- normalizePath(opt$inputs); OUT <- opt$out
EXOME_MB <- as.numeric(opt$exome_mb); AMP_RATIO <- as.numeric(opt$amp_ratio)
MAX_HOMDEL_MB <- as.numeric(opt$max_homdel_mb)
if (!opt$cn %in% c("auto", "cnvkit")) stop("cn= must be auto or cnvkit")
dir.create(file.path(OUT, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "circos"), showWarnings = FALSE)
msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
wtab <- function(x, name) fwrite(x, file.path(OUT, "tables", paste0(name, ".tsv")), sep = "\t")
source(file.path(script_dir, "wgs_common.R"))   # read_snvs(), to_maf(), read_cn(), gene_coords_hg38(), gene_cn()
FORMATS <- intersect(trimws(strsplit(opt$formats, ",")[[1]]), c("pdf", "png"))
if (!length(FORMATS)) stop("formats= must be pdf, png or pdf,png")
if ("png" %in% FORMATS) dir.create(file.path(OUT, "png"), showWarnings = FALSE)
FMT <- FORMATS[1]   # format being written; try_fig() runs each figure block once per format
NOTE <- opt$note
stamp <- function() if (nzchar(NOTE))  # note in the bottom-left corner of the page
  grid::grid.text(NOTE, x = grid::unit(2, "mm"), y = grid::unit(2, "mm"), just = c("left", "bottom"),
                  gp = grid::gpar(fontsize = 7, col = "grey35"), vp = grid::viewport())
# Pages on open_fig() devices are stamped when they are finished (just before the next page starts, and at
# close_fig()), so the note sits on top of whatever was drawn. ggsave() figures get it as a caption instead.
FIG_DEVS <- new.env()   # device number -> TRUE once a page has been started on it
page_started <- function() { d <- as.character(dev.cur()); if (exists(d, envir = FIG_DEVS)) assign(d, TRUE, envir = FIG_DEVS) }
page_ending <- function() {
  d <- as.character(dev.cur())
  if (exists(d, envir = FIG_DEVS) && get(d, envir = FIG_DEVS)) stamp()
}
if (nzchar(NOTE)) {
  setHook("before.plot.new", function() if (par("page")) page_ending())   # par("page"): next plot.new is a new page
  setHook("before.grid.newpage", function() page_ending())
  setHook("plot.new", function() page_started()); setHook("grid.newpage", function() page_started())
}
open_fig <- function(name, width, height) {  # graphics device for multi-page / base-graphics figures
  if (FMT == "pdf") pdf(file.path(OUT, paste0(name, ".pdf")), width = width, height = height)
  else ragg::agg_png(file.path(OUT, "png", paste0(name, "_%02d.png")), width = width, height = height, units = "in", res = 200)
  assign(as.character(dev.cur()), FALSE, envir = FIG_DEVS)
}
close_fig <- function() {
  page_ending(); d <- as.character(dev.cur())
  if (exists(d, envir = FIG_DEVS)) rm(list = d, envir = FIG_DEVS)
  invisible(dev.off())
}
save_pdf <- function(p, name, w = 10, h = 6) {
  if (nzchar(NOTE)) p <- p + patchwork::plot_annotation(caption = NOTE,
                                                        theme = theme(plot.caption = element_text(hjust = 0, size = 8, colour = "grey35")))
  f <- if (FMT == "pdf") file.path(OUT, paste0(name, ".pdf")) else file.path(OUT, "png", paste0(name, ".png"))
  ggsave(f, p, width = w, height = h, limitsize = FALSE, dpi = 200); msg("wrote", f)
}
try_fig <- function(name, expr) {  # one failing figure must not stop the others; runs once per format
  e <- substitute(expr)
  for (f in FORMATS) {
    assign("FMT", f, envir = .GlobalEnv)
    tryCatch(eval(e, envir = .GlobalEnv), error = function(err) {
      while (dev.cur() > 1) close_fig()   # close a device left open by the failure
      msg("FAILED", name, paste0("(", f, "):"), conditionMessage(err))
    })
  }
}

HPV_COL <- c("HPV+" = "#7B3294", "HPV-" = "#E66101", "unknown" = "grey60")
SBS6_COL <- c("C>A" = "#03BCEE", "C>G" = "#010101", "C>T" = "#E32926", "T>A" = "#CAC9C9", "T>C" = "#A1CE63", "T>G" = "#EBC6C4")
CHROMS <- paste0("chr", c(1:22, "X"))
theme_set(theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey92")))

# ---------------------------------------------------------------- samples and clinical
pairs <- fread(file.path(IN, "pairs.tsv"))
clin_raw <- fread(opt$clinical)
pcol <- intersect(c("patient_id", "patient"), names(clin_raw))[1]
if (is.na(pcol) || !"hpv_status" %in% names(clin_raw)) stop(opt$clinical, " needs patient_id and hpv_status columns")
clin <- unique(clin_raw[, .(patient = get(pcol), hpv_raw = tolower(as.character(hpv_status)),
                            sex = if ("sex" %in% names(clin_raw)) as.character(sex) else NA_character_)])
clin[, HPV := fcase(hpv_raw %in% c("positive", "pos", "+", "hpv+", "1", "yes"), "HPV+",
                    hpv_raw %in% c("negative", "neg", "-", "hpv-", "0", "no"), "HPV-", default = "unknown")]
clin <- unique(clin[, .(patient, HPV, sex)], by = "patient")
pairs <- merge(pairs, clin, by = "patient", all.x = TRUE)
pairs[is.na(HPV), HPV := "unknown"]
pairs[, HPV := factor(HPV, levels = names(HPV_COL))]
msg(nrow(pairs), "pairs:", paste(names(table(pairs$HPV)), table(pairs$HPV), collapse = ", "))
PATIENT_ORDER <- pairs[order(HPV, patient), patient]

drivers <- fread(opt$drivers, fill = TRUE)
drivers[, tier := as.integer(tier)]
POWER_MIN <- as.numeric(opt$power_min)
DET <- if (nzchar(opt$coverage)) read_detectability(opt$coverage, POWER_MIN) else NULL
if (!is.null(DET)) {
  DET <- DET[patient %in% pairs$patient]
  msg("detectability:", DET[gene %in% drivers$gene, sum(!assessable)], "of", DET[gene %in% drivers$gene, .N],
      "tumor x driver-gene combinations below detection power", POWER_MIN)
  if (!nrow(DET)) msg("WARNING: no patient in", opt$coverage, "matches pairs.tsv")
  wtab(DET[gene %in% c(drivers$gene, "TERT_promoter")][order(gene, patient)], "driver_detectability")
  # coding-sequence coverage limits mutation calls only; genes that matter by amplification alone (CCND1, EGFR, ...)
  # come from copy-number segments and are never masked
  DET[gene %in% drivers[!grepl("mut", alteration), gene], assessable := TRUE]
}
NA_COL <- "#8C8C8C"   # "not assessable" (low coverage) in the oncoprint
LOW_COL <- "#80CDC1"  # "low support" mutation (not in the consensus; few reads) in the oncoprint and 07c tracks
LOWS <- NULL
if (nzchar(opt$lowsupport)) {
  lf <- opt$lowsupport
  if (dir.exists(lf)) lf <- list.files(lf, "_low_support\\.tsv$", full.names = TRUE, recursive = TRUE)
  if (length(lf) != 1 || !file.exists(lf)) stop("lowsupport=: need one *_low_support.tsv (found ", length(lf), ")")
  LOWS <- fread(lf, sep = "\t", colClasses = "character")[patient %in% pairs$patient]
  LOWS <- unique(LOWS, by = c("patient", "gene", "pos", "ref", "alt"))
  msg("low-support mutations:", nrow(LOWS), "in", uniqueN(LOWS$patient), "tumors (", paste(unique(LOWS$gene), collapse = ","), ")")
  wtab(LOWS, "low_support_mutations")
}
low_cells <- function(confirmed) {  # patient x gene low-support cells without a confirmed mutation of that gene
  if (is.null(LOWS) || !nrow(LOWS)) return(data.table(gene = character(), patient = character()))
  unique(LOWS[, .(gene, patient)])[!confirmed, on = c("gene", "patient")]
}

# ---------------------------------------------------------------- gene coordinates (hg38, Entrez genes)
gene_coords <- gene_coords_hg38(CHROMS)
miss <- setdiff(drivers$gene, gene_coords$gene)
if (length(miss)) msg("driver genes without hg38 coordinates (CN calls skipped):", paste(miss, collapse = ", "))
chrom_len <- local({
  sl <- GenomeInfoDb::seqlengths(BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38)[CHROMS]
  data.table(chrom = CHROMS, len = as.numeric(sl), offset = c(0, cumsum(as.numeric(sl))[-length(sl)]))
})
genome_x <- function(chrom, pos) chrom_len$offset[match(chrom, chrom_len$chrom)] + pos
chrom_axis <- function() {  # x axis for genome-wide plots
  mids <- chrom_len[chrom %in% CHROMS, offset + len / 2]
  list(scale_x_continuous(breaks = mids, labels = sub("chr", "", chrom_len$chrom), expand = c(0, 0),
                          limits = c(0, sum(chrom_len$len))),
       geom_vline(xintercept = chrom_len$offset[-1], colour = "grey80", linewidth = 0.2))
}

msg("reading SNVs/indels")
V <- read_snvs(IN, pairs, CHROMS)
MAF <- to_maf(V)
wtab(MAF, "consensus_maf")
msg(nrow(V), "consensus SNV/MNV/indels,", sum(MAF$Variant_Classification %in% NONSYN), "non-synonymous")

msg("reading copy number")
CN <- read_cn(IN, pairs, CHROMS, opt$cn, AMP_RATIO, MAX_HOMDEL_MB)
PP <- merge(pairs[, .(patient, HPV)], CN$pp, by = "patient", all.x = TRUE)
PP[, wgd_proxy := !is.na(ploidy) & cn_source == "ASCAT" & ploidy >= 2.7]
wtab(PP, "purity_ploidy")
msg("ASCAT:", paste(PP[, sprintf("%s %s", patient, ascat_status)], collapse = "; "))
if (any(PP$cn_source == "CNVkit", na.rm = TRUE))
  msg("no ASCAT fit, CNVkit used for:", paste(PP[cn_source == "CNVkit", patient], collapse = ", "))
# * marks CNVkit fallback tumors, only when the cohort mixes ASCAT and CNVkit (cn=auto)
label_pt <- function(p) paste0(p, ifelse(any(PP$cn_source %in% "ASCAT") & PP$cn_source[match(p, PP$patient)] %in% "CNVkit", "*", ""))

# FGA: fraction of the autosomal genome not at the sample's baseline copy number
FGA <- CN$seg[!chrom %in% c("chrX", "chrY"), .(fga = sum((end - start) * (state != "neutral")) / sum(end - start),
                                               loh_frac = sum((end - start) * (loh %in% TRUE)) / sum(end - start)),
              by = patient]

# gene-level CN for the driver list (amp / homdel only, the events that matter for drivers)
cn_genes <- gene_cn(CN$seg, gene_coords, drivers$gene)
wtab(cn_genes, "driver_gene_copy_number")

# ---------------------------------------------------------------- SVs
read_svs <- function() {
  out <- list()
  for (i in seq_len(nrow(pairs))) {
    P <- pairs$pair[i]; f <- file.path(IN, "sv", paste0(P, ".tsv"))
    if (!file.exists(f) || file.size(f) == 0) next
    d <- fread(f, header = FALSE, sep = "\t", colClasses = "character", fill = TRUE)
    s <- names(d)[-(1:9)]
    nm <- sapply(s, function(cn) sub("=.*", "", d[[cn]][1]))
    tcol <- s[endsWith(nm, pairs$tumor[i])]
    tsup <- if (length(tcol) == 1) {
      pr <- tstrsplit(sub("^[^=]*=", "", d[[tcol]]), "=", fixed = TRUE)   # PR=SR, each "ref,alt"
      alt_of <- function(x) suppressWarnings(as.integer(sub(".*,", "", x)))
      rowSums(cbind(alt_of(pr[[1]]), alt_of(pr[[2]])), na.rm = TRUE)
    } else NA_integer_
    out[[P]] <- data.table(patient = pairs$patient[i], chrom = d$V1, pos = as.integer(d$V2), id = d$V3, alt = d$V4,
                           svtype = d$V5, end = suppressWarnings(as.integer(d$V6)), mateid = d$V7,
                           svlen = suppressWarnings(as.integer(d$V8)), score = suppressWarnings(as.integer(d$V9)),
                           tumor_alt_reads = tsup)
  }
  sv <- rbindlist(out)
  if (!nrow(sv)) return(sv)
  # BND: one row per pair of mates, partner from the ALT (N]chr5:123] etc.)
  sv[svtype == "BND", `:=`(chrom2 = sub(".*[][]([^:]+):([0-9]+)[][].*", "\\1", alt),
                           pos2 = as.integer(sub(".*[][]([^:]+):([0-9]+)[][].*", "\\2", alt)))]
  sv <- sv[svtype != "BND" | mateid == "." | id < mateid]
  sv[svtype != "BND", `:=`(chrom2 = chrom, pos2 = fifelse(is.na(end), pos, end))]
  sv[, class := fcase(svtype == "BND" & chrom != chrom2, "TRA", svtype == "BND", "BND (intra)", default = svtype)]
  sv[chrom %in% CHROMS & chrom2 %in% CHROMS]
}
msg("reading SVs")
SV <- read_svs()
SV_COUNT <- if (nrow(SV)) SV[, .N, by = .(patient, class)] else data.table(patient = character(), class = character(), N = integer())
wtab(SV, "somatic_sv")

# ---------------------------------------------------------------- per-patient summary (TMB etc.)
SUM <- V[, .(n_all = .N, n_snv = sum(vtype == "SNP"), n_mnv = sum(vtype %in% c("DNP", "TNP", "ONP")),
             n_indel = sum(vtype %in% c("INS", "DEL")), n_nonsyn = sum(Variant_Classification %in% NONSYN)), by = patient]
SUM <- merge(pairs[, .(patient, HPV)], SUM, by = "patient", all.x = TRUE)
# genome denominator: per-pair callable Mb (bundle's callable_mb.tsv) or a fixed size
CALLABLE_FILE <- file.path(IN, "callable_mb.tsv")
if (opt$genome_mb == "auto" && file.exists(CALLABLE_FILE)) {
  cm <- fread(CALLABLE_FILE)
  SUM[, `:=`(genome_mb = cm$callable_mb[match(patient, cm$patient)], genome_mb_source = paste("callable,", cm$thresholds[1]))]
  if (anyNA(SUM$genome_mb)) {
    msg("no callable Mb for", paste(SUM[is.na(genome_mb), patient], collapse = ", "), "- using 2,900 Mb for them")
    SUM[is.na(genome_mb), `:=`(genome_mb = 2900, genome_mb_source = "fixed (no callable Mb)")]
  }
  msg("TMB denominator: callable Mb per pair, median", round(median(SUM$genome_mb)), "range",
      paste(round(range(SUM$genome_mb)), collapse = "-"))
} else {
  fixed <- if (opt$genome_mb == "auto") 2900 else as.numeric(opt$genome_mb)
  SUM[, `:=`(genome_mb = fixed, genome_mb_source = "fixed")]
  msg("TMB denominator: fixed", fixed, "Mb", if (opt$genome_mb == "auto") "(bundle has no callable_mb.tsv)" else "")
}
SUM[, `:=`(tmb_genome = n_all / genome_mb, tmb_coding = n_nonsyn / EXOME_MB)]
SUM <- merge(SUM, FGA, by = "patient", all.x = TRUE)
SUM <- merge(SUM, SV[, .(n_sv = .N), by = patient], by = "patient", all.x = TRUE)
SUM[is.na(n_sv), n_sv := 0L]
SUM <- merge(SUM, PP[, .(patient, purity, ploidy, cn_source, wgd_proxy)], by = "patient", all.x = TRUE)

hpv_test <- function(d, y) {  # Wilcoxon HPV+ vs HPV- (unknown excluded), for subtitles
  d <- d[HPV %in% c("HPV+", "HPV-") & !is.na(get(y))]
  if (length(unique(d$HPV)) < 2) return("")
  sprintf("Wilcoxon HPV+ vs HPV-: p = %.2g", suppressWarnings(wilcox.test(get(y) ~ HPV, data = d)$p.value))
}
hpv_box <- function(d, y, ylab, log = FALSE) {
  p <- ggplot(d, aes(HPV, .data[[y]], colour = HPV)) + geom_boxplot(outlier.shape = NA, width = 0.5) +
    geom_jitter(width = 0.15, height = 0, size = 2) + scale_colour_manual(values = HPV_COL, guide = "none") +
    labs(x = NULL, y = ylab, subtitle = hpv_test(d, y)) + theme(plot.subtitle = element_text(size = 8))
  if (log) p <- p + scale_y_log10()
  p
}

# ================================================================= FIGURES
# 01 waterfall / oncoplot ------------------------------------------------
try_fig("01_oncoplot", {
  suppressPackageStartupMessages(library(maftools))
  cnt <- cn_genes[, .(Gene = gene, Sample_name = patient, CN = fifelse(state == "amp", "Amp", "Del"))]
  cd <- pairs[, .(Tumor_Sample_Barcode = patient, HPV = as.character(HPV))]
  m <- read.maf(MAF[, !c("vaf", "vid")], clinicalData = cd, cnTable = if (nrow(cnt)) cnt else NULL, verbose = FALSE)
  cn_lab <- if (opt$cn == "cnvkit") "CNVkit" else "ASCAT/CNVkit"
  if (nzchar(opt$oncokb)) {   # driver events only (OncoKB)
    okm <- fread(file.path(opt$oncokb, "oncokb_mutations.tsv"), sep = "\t", quote = "")
    okm <- okm[evidence != "" & gene %in% drivers$gene]
    md <- merge(MAF[, !c("vaf", "vid")], okm[, .(Tumor_Sample_Barcode = patient, Chromosome, Start_Position,
                                                    Tumor_Seq_Allele2, okb_gene = gene)],
                by = c("Tumor_Sample_Barcode", "Chromosome", "Start_Position", "Tumor_Seq_Allele2"))
    if (nrow(md) != nrow(okm)) msg("WARNING:", nrow(okm) - nrow(md), "OncoKB driver mutations not found in this MAF (different inputs?)")
    md[, Hugo_Symbol := okb_gene][, okb_gene := NULL]   # OncoKB's gene where it differs from VEP's (overlapping genes)
    oke <- fread(file.path(opt$oncokb, "driver_events.tsv"), sep = "\t", quote = "")
    cnd <- oke[event %in% c("amp", "homdel") & on_driver_list == TRUE,
               .(Gene = gene, Sample_name = patient, CN = fifelse(event == "amp", "Amp", "Del"))]
    md_drv <- read.maf(md, clinicalData = cd, cnTable = if (nrow(cnd)) cnd else NULL, verbose = FALSE)
    maf_in <- md; cn_in <- cnd
    altered <- unique(c(md_drv@data[, as.character(Hugo_Symbol)], cnd$Gene))
    plot_maf <- md_drv
    top_bar <- as.data.frame(SUM[, .(Tumor_Sample_Barcode = patient, `Coding TMB (/Mb)` = tmb_coding)])
    title01 <- sprintf("HNSCC driver events: OncoKB oncogenic/likely oncogenic (consensus SNV/indel + %s amp/homdel)", cn_lab)
  } else {
    altered <- unique(c(m@data[Variant_Classification %in% NONSYN, as.character(Hugo_Symbol)], cnt$Gene))
    plot_maf <- m
    maf_in <- MAF[, !c("vaf", "vid")]; cn_in <- cnt
    top_bar <- NULL   # maftools default: non-synonymous mutations per tumor ("TMB")
    title01 <- sprintf("HNSCC drivers (consensus SNV/indel + %s amp/homdel)", cn_lab)
  }
  # low-support mutations: drawn like a CN event (own colour), only where the gene has no confirmed mutation
  confirmed <- unique(plot_maf@data[, .(gene = as.character(Hugo_Symbol), patient = as.character(Tumor_Sample_Barcode))])
  lowc <- low_cells(confirmed)[gene %in% drivers$gene]
  low_cn <- lowc[, .(Gene = gene, Sample_name = patient, CN = rep("Low support", .N))]
  vc <- maftools:::get_vcColors(websafe = FALSE); vc["Low support"] <- LOW_COL; vc["Not assessable"] <- NA_COL
  low_txt <- if (nrow(lowc)) sprintf("Teal = low-support mutation (%d tumors: in the reads or one caller, not in the consensus; not counted in TMB)",
                                     uniqueN(lowc$patient)) else ""
  genes <- drivers[gene %in% c(altered, lowc$gene)][order(tier), gene]
  if (!length(genes)) stop("no driver gene altered")
  ann_col <- list(HPV = HPV_COL[c("HPV+", "HPV-", "unknown")])
  if (is.null(DET)) {
    if (nrow(lowc)) plot_maf <- read.maf(maf_in, clinicalData = cd, cnTable = rbind(cn_in, low_cn), verbose = FALSE)
    open_fig("01_oncoplot_drivers", width = 12, height = 3 + 0.22 * length(genes))
    oncoplot(plot_maf, genes = genes, clinicalFeatures = "HPV", annotationColor = ann_col, sortByAnnotation = TRUE,
             removeNonMutated = FALSE, showTumorSampleBarcodes = TRUE, cohortSize = nrow(pairs), titleText = title01,
             topBarData = top_bar, colors = vc)
    if (nzchar(low_txt)) mtext(paste0(low_txt, "; percentages include them"), side = 1, outer = TRUE, line = -1.2, cex = 0.8, col = "grey25")
  } else {
    # not assessable = low detection power and no alteration seen; drawn like a CN event (grey bar), but kept out
    # of the sample order (taken from the unmasked plot), the top bar and the percentages (left bar = % altered
    # among tumors where the gene is assessable)
    alt_cells <- unique(rbind(plot_maf@data[, .(gene = as.character(Hugo_Symbol), patient = as.character(Tumor_Sample_Barcode))],
                              cn_in[, .(gene = as.character(Gene), patient = as.character(Sample_name))]))
    alt_cells <- alt_cells[gene %in% genes]
    genes_alt <- genes
    # tier-1 mutation drivers are shown even without a detected alteration when some tumors cannot be assessed
    # (otherwise e.g. TP53 would silently drop out of the figure)
    genes <- drivers[gene %in% genes_alt | gene %in% lowc$gene |
                     (tier == 1 & grepl("mut", alteration) & gene %in% DET[assessable == FALSE, gene])][order(tier), gene]
    na_cells <- DET[gene %in% genes & !assessable][!alt_cells, on = c("gene", "patient")][!lowc, on = c("gene", "patient")]
    pdf(NULL, width = 12.5, height = 3.3 + 0.22 * length(genes))   # first pass: sample order only
    ord <- oncoplot(plot_maf, genes = genes_alt, clinicalFeatures = "HPV", annotationColor = ann_col, sortByAnnotation = TRUE,
                    removeNonMutated = FALSE, cohortSize = nrow(pairs))
    dev.off()
    s_order <- colnames(ord$oncomatrix)
    s_order <- c(s_order, setdiff(pairs[order(HPV, patient), patient], s_order))
    cn_all <- rbind(cn_in, na_cells[, .(Gene = gene, Sample_name = patient, CN = rep("Not assessable", .N))], low_cn)
    plot_na <- read.maf(maf_in, clinicalData = cd, cnTable = cn_all, verbose = FALSE)
    ev <- DET[gene %in% genes]
    # assessable = enough coverage, or an alteration was found anyway; a low-support cell is neither altered nor
    # wild type, so it is left out of the denominator
    pct <- data.table(gene = genes)[, `:=`(n_assess = vapply(gene, function(g) sum((!pairs$patient %in% ev[gene == g & !assessable, patient] |
                                                                                  pairs$patient %in% alt_cells[gene == g, patient]) &
                                                                                 !pairs$patient %in% lowc[gene == g, patient]), 1L),
                                           n_alt = vapply(gene, function(g) alt_cells[gene == g, uniqueN(patient)], 1L),
                                           n_low_support = vapply(gene, function(g) lowc[gene == g, uniqueN(patient)], 1L))]
    pct[, pct_altered := ifelse(n_assess > 0, 100 * n_alt / n_assess, NA_real_)]
    # row order by detected alterations (maftools would otherwise count the grey "not assessable" bars)
    # (low-support cells count for the row order only, so e.g. TP53 is not pushed to the bottom; not for the %)
    genes <- pct[order(-(n_alt + n_low_support), -n_alt, match(gene, drivers$gene)), gene]
    open_fig("01_oncoplot_drivers", width = 12.5, height = 3.3 + 0.22 * length(genes))
    oncoplot(plot_na, genes = genes, clinicalFeatures = "HPV", annotationColor = ann_col, sampleOrder = s_order,
             removeNonMutated = FALSE, showTumorSampleBarcodes = TRUE, cohortSize = nrow(pairs), colors = vc,
             titleText = title01, topBarData = top_bar, includeColBarCN = FALSE, showPct = FALSE,
             leftBarData = setNames(as.data.frame(pct[, .(gene, pct_altered)]), c("gene", "% altered (assessable)")),
             leftBarLims = c(0, 100), SampleNamefontSize = 0.8, keepGeneOrder = TRUE,
             anno_height = 1.5)   # left bar + HPV row + sample names: maftools' default anno_height gives "margins too large"
    mtext(sprintf("Grey bar = not assessable (detection power < %g, no alteration seen); left bar = %% altered among assessable tumors",
                  POWER_MIN), side = 3, outer = TRUE, line = -2.4, cex = 0.8, col = "grey25")
    if (nzchar(low_txt)) mtext(paste0(low_txt, "; left out of the %"), side = 1, outer = TRUE, line = -1.2, cex = 0.8, col = "grey25")
    wtab(pct, "oncoplot_pct_altered_assessable")
  }
  close_fig(); msg("wrote 01_oncoplot_drivers.pdf")
  open_fig("01b_oncoplot_top_mutated", width = 12, height = 8)
  oncoplot(m, top = 25, clinicalFeatures = "HPV", annotationColor = ann_col, sortByAnnotation = TRUE,
           cohortSize = nrow(pairs), titleText = "Top 25 mutated genes (unfiltered: large genes such as TTN rank high)")
  close_fig()
  # lollipops for the tier-1/2 mutation drivers that are mutated here
  lg <- intersect(drivers[tier <= 2 & grepl("mut", alteration), gene], m@data[, unique(as.character(Hugo_Symbol))])
  if (length(lg)) {
    open_fig("01c_lollipops", width = 10, height = 4)
    for (g in lg) {   # label the residues hit more than once
      pos <- m@data[Hugo_Symbol == g, .N, by = .(aa = as.numeric(gsub("\\D", "", sub("^p\\.[A-Za-z*]+([0-9]+).*", "\\1", HGVSp_Short))))][N > 1 & !is.na(aa), aa]
      r <- try(lollipopPlot(m, gene = g, AACol = "HGVSp_Short", showMutationRate = TRUE,
                            labelPos = if (length(pos)) pos else NULL), silent = TRUE)
      if (inherits(r, "try-error")) msg("lollipop", g, "failed:", conditionMessage(attr(r, "condition")))
    }
    close_fig(); msg("wrote 01c_lollipops.pdf")
  }
  open_fig("01d_tcga_compare", width = 12, height = 5)
  try(tcgaCompare(m, cohortName = "This cohort", capture_size = EXOME_MB, logscale = TRUE))
  close_fig()
  assign("MAFOBJ", m, envir = .GlobalEnv)
})

# 02 TMB per sample -------------------------------------------------------
try_fig("02_tmb", {
  d <- SUM[!is.na(n_all)]
  d[, patient := factor(patient, levels = d[order(tmb_genome), patient])]
  long <- melt(d[, .(patient, HPV, genome_mb, SNV = n_snv, MNV = n_mnv, indel = n_indel)], id.vars = c("patient", "HPV", "genome_mb"))
  p1 <- ggplot(long, aes(patient, value / genome_mb, fill = variable)) + geom_col(width = 0.8) +
    scale_fill_manual(values = c(SNV = "grey35", MNV = "#D7191C", indel = "#2C7BB6"), name = NULL) +
    labs(x = NULL, y = "mutations / Mb (genome)", title = "Tumor mutational burden (consensus calls)") +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7))
  strip <- ggplot(d, aes(patient, 1, fill = HPV)) + geom_tile() + scale_fill_manual(values = HPV_COL) +
    theme_void() + theme(legend.position = "bottom")
  p2 <- hpv_box(d, "tmb_genome", "mutations / Mb (genome)", log = TRUE) + ggtitle("Whole-genome TMB")
  p3 <- hpv_box(d, "tmb_coding", sprintf("non-syn / Mb (coding, %g Mb)", EXOME_MB), log = TRUE) + ggtitle("Coding TMB")
  save_pdf((p1 / strip + plot_layout(heights = c(10, 1))) | (p2 / p3), "02_tmb", w = 14, h = 7)
})
wtab(SUM, "per_patient_summary")

# 03-04 signatures: SBS96, DBS, ID83 --------------------------------------
SIG <- NULL
try_fig("03_signatures", {
  suppressPackageStartupMessages({ library(MutationalPatterns); library(GenomicRanges); library(BSgenome.Hsapiens.UCSC.hg38) })
  REFG <- "BSgenome.Hsapiens.UCSC.hg38"
  sl <- GenomeInfoDb::seqlengths(BSgenome.Hsapiens.UCSC.hg38)[CHROMS]
  # MNVs are split back into SNVs; MutationalPatterns re-merges adjacent SNVs into DBS (PCAWG convention)
  sub_ <- V[vtype %in% c("SNP", "DNP", "TNP", "ONP")]
  atoms <- sub_[, .(k = seq_len(nchar(ref))), by = .(vid, patient, chrom, pos, ref, alt)]
  atoms <- atoms[, .(patient, chrom, pos = pos + k - 1L, ref = substr(ref, k, k), alt = substr(alt, k, k))][ref != alt]
  ind <- V[vtype %in% c("INS", "DEL"), .(patient, chrom, pos, ref, alt)]
  mkgr <- function(d) {
    gr <- GRanges(d$chrom, IRanges(d$pos, width = nchar(d$ref)), seqinfo = GenomeInfoDb::Seqinfo(CHROMS, sl, genome = "hg38"))
    gr$REF <- Biostrings::DNAStringSet(d$ref); gr$ALT <- Biostrings::DNAStringSetList(as.list(d$alt))
    gr$QUAL <- 0; gr$FILTER <- "PASS"; names(gr) <- NULL; sort(gr)
  }
  pts <- intersect(PATIENT_ORDER, unique(V$patient))
  grl_sub <- GRangesList(lapply(setNames(pts, pts), function(p) mkgr(atoms[patient == p])))
  grl_ind <- GRangesList(lapply(setNames(pts, pts), function(p) mkgr(ind[patient == p])))

  snv <- suppressMessages(get_mut_type(grl_sub, "snv"))
  dbs <- suppressMessages(get_mut_type(grl_sub, "dbs"))
  mm <- mut_matrix(snv, ref_genome = REFG)
  cosmic_sbs <- get_known_signatures("snv", genome = "GRCh38")
  fit <- fit_to_signatures_strict(mm, cosmic_sbs, max_delta = 0.004)$fit_res
  contrib <- as.data.table(fit$contribution, keep.rownames = "signature")
  contrib <- melt(contrib, id.vars = "signature", variable.name = "patient", value.name = "mutations")
  contrib <- merge(contrib, pairs[, .(patient, HPV)], by = "patient")
  wtab(contrib, "sbs_signature_contributions")
  wtab(as.data.table(mm, keep.rownames = "context"), "sbs96_matrix")

  dbs_ctx <- get_dbs_context(dbs); dbs_mat <- count_dbs_contexts(dbs_ctx)
  ind_ctx <- get_indel_context(get_mut_type(grl_ind, "indel"), REFG); ind_mat <- count_indel_contexts(ind_ctx)
  wtab(as.data.table(dbs_mat, keep.rownames = "context"), "dbs78_matrix")
  wtab(as.data.table(ind_mat, keep.rownames = "context"), "id83_matrix")
  SIG <<- list(mm = mm, contrib = contrib, dbs = dbs_mat, ind = ind_mat, snv = snv)

  by_group <- function(mat) {  # sum the samples of each HPV group
    g <- as.character(pairs$HPV[match(colnames(mat), pairs$patient)])
    sapply(split(seq_len(ncol(mat)), g), function(j) rowSums(mat[, j, drop = FALSE]))
  }
  open_fig("03_sbs96_profiles", width = 12, height = 5)
  print(plot_96_profile(by_group(mm), condensed = TRUE) + ggtitle("SBS96, pooled by HPV status"))
  for (j in split(seq_len(ncol(mm)), ceiling(seq_len(ncol(mm)) / 6)))
    print(plot_96_profile(mm[, j, drop = FALSE], condensed = TRUE))
  close_fig(); msg("wrote 03_sbs96_profiles.pdf")

  # exposures: signatures with >= 5% of mutations in some sample, the rest as "other"
  top <- contrib[, .(mx = max(mutations / sum(mutations))), by = .(signature)]
  contrib[, frac := mutations / sum(mutations), by = patient]
  keep <- contrib[, .(mx = max(frac)), by = signature][mx >= 0.05, signature]
  cc <- copy(contrib)[, signature := fifelse(signature %in% keep, signature, "other")][, .(mutations = sum(mutations), frac = sum(frac)), by = .(patient, HPV, signature)]
  cc[, patient := factor(patient, levels = PATIENT_ORDER)]
  ann <- c(SBS1 = "clock-like", SBS5 = "clock-like", SBS2 = "APOBEC", SBS13 = "APOBEC", SBS4 = "tobacco",
           SBS92 = "tobacco (smoking, bladder)", SBS18 = "ROS", SBS40 = "clock-like", SBS3 = "HR deficiency", SBS16 = "alcohol?")
  cc[, label := fifelse(signature %in% names(ann), paste0(signature, " (", ann[signature], ")"), signature)]
  pa <- ggplot(cc, aes(patient, mutations, fill = label)) + geom_col() + facet_grid(~HPV, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = "SNVs", fill = NULL, title = "SBS signature exposures (COSMIC v3.2 refit, strict)") +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 7))
  pb <- pa + aes(y = frac) + labs(y = "fraction of SNVs", title = NULL)
  save_pdf(pa / pb, "03b_sbs_exposures", w = 13, h = 9)

  # 04 tobacco: DBS78 + ID83 profiles, SBS4 / CC>NN / ID3-like per patient
  open_fig("04_dbs_indel_profiles", width = 12, height = 5)
  print(plot_dbs_contexts(by_group(dbs_mat), same_y = FALSE) + ggtitle("DBS78, pooled by HPV status (tobacco: DBS2, CC>AA)"))
  print(plot_main_dbs_contexts(dbs_mat))
  print(plot_indel_contexts(by_group(ind_mat), condensed = TRUE) + ggtitle("ID83, pooled by HPV status (tobacco: ID3, 1-bp C deletions)"))
  for (j in split(seq_len(ncol(ind_mat)), ceiling(seq_len(ncol(ind_mat)) / 6)))
    print(plot_indel_contexts(ind_mat[, j, drop = FALSE], condensed = TRUE))
  close_fig(); msg("wrote 04_dbs_indel_profiles.pdf")

  cc_aa <- colSums(dbs_mat[grepl("^CC_", rownames(dbs_mat)), , drop = FALSE])
  id3 <- colSums(ind_mat[grepl("^1_C_deletion", rownames(ind_mat)) & !grepl("_[45]\\+?$", rownames(ind_mat)), , drop = FALSE])
  tob <- data.table(patient = colnames(mm),
                    SBS4 = sapply(colnames(mm), function(p) contrib[patient == p & signature == "SBS4", sum(mutations)]),
                    dbs_total = colSums(dbs_mat)[colnames(mm)], dbs_CC = cc_aa[colnames(mm)],
                    id_total = colSums(ind_mat)[colnames(mm)], id_1bpC_del_short = id3[colnames(mm)])
  tob <- merge(tob, pairs[, .(patient, HPV)], by = "patient")
  tob[, `:=`(SBS4_frac = SBS4 / colSums(mm)[patient], dbs_CC_frac = dbs_CC / pmax(dbs_total, 1),
             id3_frac = id_1bpC_del_short / pmax(id_total, 1))]
  wtab(tob, "tobacco_indicators")
  save_pdf(hpv_box(tob, "SBS4_frac", "SBS4 fraction of SNVs") + ggtitle("SBS4") |
           hpv_box(tob, "dbs_CC_frac", "CC>NN fraction of DBS") + ggtitle("DBS at CC (DBS2-like)") |
           hpv_box(tob, "id3_frac", "1-bp C deletions (short runs) / indels") + ggtitle("ID3-like"),
           "04b_tobacco_indicators", w = 12, h = 4.5)
})

# 05 rainfall plots + kataegis -------------------------------------------
try_fig("05_rainfall", {
  s <- V[vtype == "SNP"]
  s[, cls := paste0(ref, ">", alt)]
  flip <- s$ref %in% c("A", "G")
  comp <- function(x) chartr("ACGT", "TGCA", x)
  s[flip, cls := paste0(comp(ref), ">", comp(alt))]
  setorder(s, patient, chrom, pos)
  s[, imd := c(NA, diff(pos)), by = .(patient, chrom)]
  s[, gx := genome_x(chrom, pos)]
  # kataegis: >= 6 consecutive SNVs with mean inter-mutation distance <= 1 kb (Alexandrov 2013)
  kat <- s[!is.na(imd), {
    r <- rle(imd <= 1000); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
    k <- which(r$values & r$lengths >= 5)
    if (length(k)) .(start = pos[starts[k]] - imd[starts[k]], end = pos[ends[k]], n = r$lengths[k] + 1L,
                     frac_C = sapply(k, function(j) mean(substr(cls[starts[j]:ends[j]], 1, 1) == "C")))
    else .(start = integer(), end = integer(), n = integer(), frac_C = numeric())
  }, by = .(patient, chrom)]
  wtab(kat, "kataegis_foci")
  open_fig("05_rainfall", width = 13, height = 4)
  for (p in PATIENT_ORDER) {
    d <- s[patient == p & !is.na(imd)]
    if (!nrow(d)) next
    g <- ggplot(d, aes(gx, imd, colour = cls)) + geom_point(size = 0.4, alpha = 0.6) + chrom_axis() +
      scale_y_log10() + scale_colour_manual(values = SBS6_COL, name = NULL) +
      labs(x = NULL, y = "inter-mutation distance (bp)",
           title = sprintf("%s (%s): %d SNVs, %d kataegis foci", p, pairs$HPV[pairs$patient == p], nrow(d), nrow(kat[patient == p]))) +
      guides(colour = guide_legend(override.aes = list(size = 2)))
    print(g)
  }
  close_fig(); msg("wrote 05_rainfall.pdf")
})

# 06 APOBEC vs HPV --------------------------------------------------------
try_fig("06_apobec", {
  if (is.null(SIG)) stop("signature step failed")
  suppressPackageStartupMessages(library(BSgenome.Hsapiens.UCSC.hg38))
  # APOBEC enrichment (Roberts 2013): TCW fraction of mutated C vs TCW fraction of Cs within +-20 bp
  s <- V[vtype == "SNP" & ref %in% c("C", "G") & alt != ref]
  win <- Biostrings::getSeq(BSgenome.Hsapiens.UCSC.hg38, GenomicRanges::GRanges(s$chrom, IRanges::IRanges(s$pos - 20, s$pos + 20)))
  win[s$ref == "G"] <- Biostrings::reverseComplement(win[s$ref == "G"])   # mutated base is now a C at position 21
  tri <- Biostrings::subseq(win, 20, 22)
  s[, tcw_mut := grepl("^TC[AT]$", as.character(tri))]
  s[, apo_alt := fifelse(ref == "C", alt, chartr("ACGT", "TGCA", alt)) %in% c("T", "G")]
  s[, `:=`(n_tcw_ctx = Biostrings::vcountPattern("TCW", win, fixed = FALSE) +
                       Biostrings::vcountPattern("WGA", win, fixed = FALSE),
           n_c_ctx = Biostrings::letterFrequency(win, "CG")[, 1])]
  apo <- s[, .(mut_tcw = sum(tcw_mut & apo_alt), mut_c = sum(apo_alt),
               ctx_tcw = sum(n_tcw_ctx), ctx_c = sum(n_c_ctx)), by = patient]
  apo[, enrichment := (mut_tcw / mut_c) / (ctx_tcw / ctx_c)]
  apo[, p_fisher := mapply(function(a, b, c, d) fisher.test(matrix(c(a, b - a, c, d - c), 2), alternative = "greater")$p.value,
                           mut_tcw, mut_c, ctx_tcw, ctx_c)]
  apo[, q := p.adjust(p_fisher, "BH")]
  sig <- SIG$contrib[, .(apobec_sbs = sum(mutations[signature %in% c("SBS2", "SBS13")]), total = sum(mutations)), by = patient]
  apo <- merge(merge(apo, sig, by = "patient"), pairs[, .(patient, HPV)], by = "patient")
  apo[, `:=`(apobec_frac = apobec_sbs / total, apobec_high = q < 0.05 & enrichment > 2)]
  # PIK3CA helical hotspots are APOBEC-type (TCW) mutations
  hel <- MAF[Hugo_Symbol == "PIK3CA" & HGVSp_Short %in% c("p.E542K", "p.E545K"), unique(Tumor_Sample_Barcode)]
  apo[, PIK3CA_helical := patient %in% hel]
  wtab(apo, "apobec")
  p1 <- hpv_box(apo, "apobec_frac", "SBS2 + SBS13 fraction of SNVs") + ggtitle("APOBEC signature share")
  p2 <- hpv_box(apo, "enrichment", "APOBEC enrichment (TCW)") + geom_hline(yintercept = 2, linetype = 2, colour = "grey50") +
    ggtitle("APOBEC motif enrichment")
  p3 <- ggplot(apo, aes(apobec_sbs + 1, total, colour = HPV, shape = PIK3CA_helical)) + geom_point(size = 2.5) +
    scale_x_log10() + scale_y_log10() + scale_colour_manual(values = HPV_COL) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 8), name = "PIK3CA E542K/E545K") +
    labs(x = "APOBEC SNVs + 1", y = "all SNVs", title = "APOBEC load vs total")
  save_pdf(p1 | p2 | p3, "06_apobec_vs_hpv", w = 15, h = 4.8)
})

# 07 genome-wide CN heatmap + frequency -----------------------------------
bin_cn <- function(seg, chroms) {  # 1 Mb bins: length-weighted log2, and the state covering most of the bin
  bins <- chrom_len[chrom %in% chroms, .(start = seq(1, len, by = 1e6)), by = .(chrom, len)]
  bins[, `:=`(end = pmin(start + 1e6 - 1, len), mid = start + 5e5)]
  b <- bins[, .(chrom, start, end, mid)]
  setkey(b, chrom, start, end)
  s <- seg[chrom %in% chroms]; setkey(s, chrom, start, end)
  o <- foverlaps(b, s, nomatch = NULL)
  o[, bp := pmin(end, i.end) - pmax(start, i.start) + 1]
  # length-weighted: a short segment no longer paints the whole 1 Mb bin
  o[, .(log2r = weighted.mean(log2r, bp), state = names(which.max(tapply(bp, state, sum)))),
    by = .(patient, chrom, mid)]
}
CN_LIM <- if (opt$cn == "cnvkit") 1 else 1.5   # colour limit; CNVkit log2 is not purity-corrected, so changes are smaller
CN_LEGEND <- if (opt$cn == "cnvkit") "log2 ratio" else "log2(CN/ploidy)"

try_fig("07_cn_heatmap", {
  o <- bin_cn(CN$seg, setdiff(CHROMS, "chrX"))
  o[, gx := genome_x(chrom, mid)]
  o <- merge(o, pairs[, .(patient, HPV)], by = "patient")
  ord <- SUM[order(HPV, -fga), patient]
  o[, lab := factor(label_pt(patient), levels = rev(label_pt(ord)))]
  LIM <- CN_LIM
  o[, val := pmax(pmin(log2r, LIM), -LIM)]
  h <- ggplot(o, aes(gx, lab, fill = val)) + geom_tile(width = 1e6, height = 1) + chrom_axis() +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-LIM, LIM), name = CN_LEGEND) +
    facet_grid(HPV ~ ., scales = "free_y", space = "free_y") +
    labs(x = NULL, y = NULL, title = if (opt$cn == "cnvkit") "Copy number (1 Mb bins; CNVkit log2 ratio, not purity-corrected)" else "Copy number (1 Mb bins; ASCAT relative to ploidy, * = CNVkit log2)") +
    theme(axis.text.y = element_text(size = 6), panel.spacing = unit(2, "pt"))
  fr <- o[HPV != "unknown", .(gain = mean(state %in% c("gain", "amp")), loss = -mean(state %in% c("loss", "homdel"))),
          by = .(HPV, gx)]
  fr <- melt(fr, id.vars = c("HPV", "gx"))
  f <- ggplot(fr, aes(gx, value, fill = variable)) + geom_col(width = 1e6) + chrom_axis() +
    facet_grid(HPV ~ .) + scale_fill_manual(values = c(gain = "#B2182B", loss = "#2166AC"), name = NULL) +
    scale_y_continuous(labels = function(x) paste0(abs(x) * 100, "%")) + labs(x = NULL, y = "patients")
  save_pdf(h / f + plot_layout(heights = c(3, 1.4)), "07_cn_heatmap", w = 15, h = 11)
  wtab(fr, "cn_frequency_by_hpv")
  d <- PP[ascat_status == "fit" | grepl("^implausible", ascat_status)]
  d[, fit := fifelse(ascat_status == "fit", "plausible", sprintf("rejected: > %g Mb homdel", MAX_HOMDEL_MB))]
  off <- PP[!patient %in% d$patient, sprintf("%s (%s)", patient, ascat_status)]
  pp <- ggplot(d, aes(ploidy, purity, colour = HPV, shape = fit)) + geom_point(size = 2.5) +
    ggrepel::geom_text_repel(aes(label = patient), size = 2.5, show.legend = FALSE) +
    geom_vline(xintercept = 2.7, linetype = 2, colour = "grey60") + scale_colour_manual(values = HPV_COL) +
    scale_shape_manual(values = c(16, 4), name = "ASCAT fit") +
    labs(title = "ASCAT purity and ploidy (dashed: ploidy 2.7, WGD proxy)",
         subtitle = paste0(if (opt$cn == "cnvkit") "Not used for copy number in these figures (cn=cnvkit).\n" else "",
                           if (length(off)) paste(strwrap(paste0("Not shown: ", paste(off, collapse = ", ")), 110), collapse = "\n") else ""))
  pp <- pp + theme(plot.subtitle = element_text(size = 8))
  save_pdf(pp, "07b_purity_ploidy", w = 7, h = 5.5)
})

# 07c clustered CN heatmap (TCGA HNSCC 2015, Fig. 1b style) ----------------
# Chromosomes 1-22, X down the side, one column per tumor, tumors clustered by copy number (Ward, Euclidean, on
# autosomal 1 Mb bins clipped to +-CN_LIM; chrX is shown but not clustered, so sex does not drive the clusters).
# Tracks: CN cluster, HPV, non-synonymous mutation in TP53/PIK3CA/HRAS/CASP8 (TCGA's tracks; a gene no tumor has
# mutated is left out and named in the title), CDKN2A (mutation / deep deletion), CCND1 amplification, coding TMB.
# Underneath: each cluster's defining features (HPV, fraction genome altered, arm-level events in >= 50% of its tumors).
# Arm-level calls (tables/cn_arm_calls.tsv): an arm is gained / lost when >= 50% of its 1 Mb bins are gain/amp or
# loss/homdel; acrocentric short arms (13p, 14p, 15p, 21p, 22p) are not called.
CENTRO_HG38_MB <- c(chr1 = 123.4, chr2 = 93.9, chr3 = 90.9, chr4 = 50.0, chr5 = 48.8, chr6 = 59.8, chr7 = 60.1,
                    chr8 = 45.2, chr9 = 43.0, chr10 = 39.8, chr11 = 53.4, chr12 = 35.5, chr13 = 17.7, chr14 = 17.2,
                    chr15 = 19.0, chr16 = 36.8, chr17 = 25.1, chr18 = 18.5, chr19 = 26.2, chr20 = 28.1, chr21 = 12.0,
                    chr22 = 15.0, chrX = 60.6)   # p/q boundary (UCSC hg38 cytoBand)
ari <- function(a, b) {   # adjusted Rand index between two clusterings of the same tumors
  t <- table(a, b); s <- sum(choose(t, 2)); x <- sum(choose(rowSums(t), 2)); y <- sum(choose(colSums(t), 2))
  e <- x * y / choose(sum(t), 2); if ((x + y) / 2 == e) return(1); (s - e) / ((x + y) / 2 - e)
}
try_fig("07c_cn_clustered", {
  suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize) })
  o <- bin_cn(CN$seg, CHROMS)
  # male chrX: show one copy as "normal" (ASCAT log2(CN/ploidy) puts it at -1; read_cn already shifts CNVkit)
  male_ascat <- PP[cn_source == "ASCAT" & patient %in% pairs[sex %in% c("XY", "M", "male"), patient], patient]
  o[chrom == "chrX" & patient %in% male_ascat & mid > PAR_HG38[1] & mid < PAR_HG38[2], log2r := log2r + 1]
  o[, bin := paste(chrom, mid)]
  bins <- unique(o[, .(bin, chrom, mid)])[order(match(chrom, CHROMS), mid)]
  M <- as.matrix(dcast(o, bin ~ patient, value.var = "log2r"), rownames = "bin")[bins$bin, , drop = FALSE]
  M <- pmax(pmin(M, CN_LIM), -CN_LIM)
  if (ncol(M) < 4) stop("fewer than 4 tumors with copy number")
  auto <- bins$chrom != "chrX" & rowSums(is.na(M)) == 0   # cluster on bins every tumor has
  hc <- hclust(dist(t(M[auto, ])), method = "ward.D2")

  # number of clusters: resampling stability (leave 20% of tumors out, recluster, compare)
  min_size <- max(3, ceiling(0.1 * ncol(M)))
  set.seed(1)
  ksel <- rbindlist(lapply(2:min(6, ncol(M) - 1), function(k) {
    cl <- cutree(hc, k)
    st <- replicate(200, { i <- sample(ncol(M), round(0.8 * ncol(M)))
                           ari(cl[i], cutree(hclust(dist(t(M[auto, i])), "ward.D2"), k)) })
    data.table(k, sizes = paste(sort(table(cl), decreasing = TRUE), collapse = "/"), smallest = min(table(cl)),
               stability_median_ari = round(median(st), 3),
               silhouette = round(mean(cluster::silhouette(cl, dist(t(M[auto, ])))[, 3]), 3))
  }))
  ksel[, eligible := smallest >= min_size]
  if (opt$cn_k == "auto") {
    cand <- ksel[eligible == TRUE]
    K <- if (nrow(cand)) cand[order(-stability_median_ari, k)][1, k] else 2L
    k_how <- sprintf("chosen by resampling stability, median ARI %.2f", ksel[k == K, stability_median_ari])
  } else { K <- as.integer(opt$cn_k); k_how <- "set by cn_k=" }
  ksel[, chosen := k == K]
  wtab(ksel, "cn_k_selection")
  msg("CN clusters:", paste(ksel[, sprintf("k=%d %s stab %.2f sil %.2f%s", k, sizes, stability_median_ari, silhouette,
                                           ifelse(chosen, " <-", ""))], collapse = "; "))
  cl <- cutree(hc, k = K)
  cl <- setNames(match(cl, unique(cl[hc$order])), names(cl))   # number clusters left to right
  pts <- colnames(M)

  # arm-level calls
  o[, arm := paste0(sub("chr", "", chrom), ifelse(mid / 1e6 < CENTRO_HG38_MB[chrom], "p", "q"))]
  arms <- o[chrom != "chrX" & !arm %in% c("13p", "14p", "15p", "21p", "22p"),
            .(n_bins = .N, frac_gain = mean(state %in% c("gain", "amp")), frac_loss = mean(state %in% c("loss", "homdel"))),
            by = .(patient, chrom, arm)]
  arms[, call := fcase(frac_gain >= 0.5, "gain", frac_loss >= 0.5, "loss", default = "")]
  wtab(arms[order(patient, match(chrom, CHROMS), arm)][, chrom := NULL], "cn_arm_calls")

  A <- data.table(patient = pts, cn_cluster = paste0("C", cl[pts]))
  A <- merge(A, pairs[, .(patient, HPV = as.character(HPV))], by = "patient", sort = FALSE)
  A <- merge(A, SUM[, .(patient, tmb_coding, fga)], by = "patient", sort = FALSE)
  A <- A[match(pts, patient)]
  nonsyn <- MAF[Variant_Classification %in% NONSYN, .(patient = Tumor_Sample_Barcode, gene = Hugo_Symbol)]
  low_cov <- function(g) if (is.null(DET)) rep(FALSE, length(pts)) else pts %in% DET[gene == g & !assessable, patient]
  low07 <- low_cells(unique(nonsyn[, .(gene, patient)]))
  mut <- function(g) {   # mutated / low support / wild type / not assessable (low coverage, no mutation seen)
    x <- ifelse(pts %in% nonsyn[gene == g, patient], "mutated", "wild type")
    x[x == "wild type" & pts %in% low07[gene == g, patient]] <- "low support"
    x[x == "wild type" & low_cov(g)] <- "not assessable"
    x
  }
  cnv <- function(g, st) pts %in% cn_genes[gene == g & state == st, patient]
  mut_genes <- c("TP53", "PIK3CA", "HRAS", "CASP8")
  for (g in mut_genes) A[, (g) := mut(g)]
  A[, CDKN2A := fcase(mut("CDKN2A") == "mutated" & cnv("CDKN2A", "homdel"), "mutated + deep deletion",
                      mut("CDKN2A") == "mutated", "mutated", cnv("CDKN2A", "homdel"), "deep deletion",
                      mut("CDKN2A") == "low support", "low support", mut("CDKN2A") == "not assessable", "not assessable",
                      default = "none")]
  A[, CCND1 := fifelse(cnv("CCND1", "amp"), "amplified", "none")]
  A[, cn_order := match(patient, pts[hc$order])]
  wtab(A[order(cn_order)], "cn_clusters")
  wtab(o[, .(patient, chrom, mid, log2r, state)], "cn_bins_1mb")

  # each cluster's defining features: arm events in >= 50% of the cluster AND >= 25 points more frequent than in the
  # other tumors (shown most frequent first, at most 8); events in >= 50% of every cluster are listed once, separately
  arm_num <- function(x) as.integer(sub("[pq]$", "", x))
  ev <- merge(arms[call != ""], A[, .(patient, cn_cluster)], by = "patient")
  n_cl <- A[, .N, by = cn_cluster]
  cnt <- ev[, .(n = .N), by = .(cn_cluster, arm, call)]
  grid_ev <- CJ(cn_cluster = n_cl$cn_cluster, ac = unique(cnt[, paste(arm, call)]))
  grid_ev[, c("arm", "call") := tstrsplit(ac, " ")][, ac := NULL]
  fq <- cnt[grid_ev, on = c("cn_cluster", "arm", "call")][is.na(n), n := 0L][n_cl, on = "cn_cluster"]
  tot <- fq[, .(n_all = sum(n)), by = .(arm, call)]
  fq <- fq[tot, on = c("arm", "call")][, `:=`(pct = n / N, pct_rest = (n_all - n) / (nrow(A) - N))]
  common <- fq[, .(all50 = all(pct >= 0.5)), by = .(arm, call)][all50 == TRUE]
  common_txt <- if (nrow(common)) paste(common[order(call, arm_num(arm)), paste(arm, call)], collapse = ", ") else ""
  fga_med <- A[, .(fga = median(fga, na.rm = TRUE)), by = cn_cluster]
  desc <- A[, .(N = .N, hpv_pos = sum(HPV == "HPV+"), hpv_neg = sum(HPV == "HPV-")), by = cn_cluster][fga_med, on = "cn_cluster"]
  desc[, events := vapply(cn_cluster, function(cc) {
    f <- fq[cn_cluster == cc & pct >= 0.5 & pct - pct_rest >= 0.25][order(-pct, -(pct - pct_rest), arm_num(arm))]
    if (!nrow(f)) return("")
    more <- if (nrow(f) > 8) sprintf("; +%d more", nrow(f) - 8) else ""
    f <- head(f, 8)
    paste0(paste(sprintf("%s %s %d/%d (others %.0f%%)", f$arm, f$call, f$n, f$N, 100 * f$pct_rest), collapse = ", "), more)
  }, ""), by = cn_cluster]
  desc[, label := fcase(fga == min(fga), "fewest copy-number alterations",
                        fga == max(fga), "most copy-number alterations", default = "")]
  desc[, text := sprintf("%s (n = %d; HPV+ %d, HPV- %d; median fraction of genome altered %.2f%s): %s",
                         cn_cluster, N, hpv_pos, hpv_neg, fga, ifelse(label != "", paste0(", ", label), ""),
                         ifelse(events == "", "no distinguishing arm-level event", events))]
  setorder(desc, cn_cluster)
  wtab(desc[, .(cn_cluster, n = N, hpv_pos, hpv_neg, median_fga = round(fga, 3), label, distinguishing_arm_events = events,
                common_to_all_clusters = common_txt)], "cn_cluster_features")
  wtab(fq[order(cn_cluster, call, arm_num(arm), arm), .(cn_cluster, arm, call, n, N, pct = round(pct, 3),
                                                         pct_other_tumors = round(pct_rest, 3))], "cn_cluster_arm_frequency")

  cl_col <- setNames(c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02")[seq_len(K)], paste0("C", seq_len(K)))
  has_low <- nrow(low07) > 0
  mcol <- if (is.null(DET)) c(mutated = "black", "wild type" = "grey92") else
    c(mutated = "black", "wild type" = "grey90", "not assessable" = NA_COL)
  if (has_low) mcol <- c(mcol[1], "low support" = LOW_COL, mcol[-1])
  shown <- mut_genes[vapply(mut_genes, function(g) any(A[[g]] %in% c("mutated", "low support", "not assessable")), logical(1))]
  hidden <- setdiff(mut_genes, shown)
  hpv_p <- A[HPV != "unknown", if (uniqueN(HPV) > 1 && uniqueN(cn_cluster) > 1)
    sprintf("CN cluster vs HPV: Fisher p = %.2g", fisher.test(table(cn_cluster, HPV))$p.value) else ""]
  anns <- c(list("CN cluster" = A$cn_cluster, HPV = A$HPV), setNames(lapply(shown, function(g) A[[g]]), shown),
            list(CDKN2A = A$CDKN2A, CCND1 = A$CCND1,
                 "Coding TMB /Mb" = anno_barplot(A$tmb_coding, height = unit(1.4, "cm"), gp = gpar(fill = "grey40", col = NA),
                                                 axis_param = list(side = "right", gp = gpar(fontsize = 7)))))
  cols <- c(list("CN cluster" = cl_col, HPV = HPV_COL[unique(A$HPV)]), setNames(rep(list(mcol), length(shown)), shown),
            list(CDKN2A = c("mutated + deep deletion" = "#542788", mutated = "black", "deep deletion" = "#2166AC",
                            "low support" = LOW_COL, none = if (is.null(DET)) "grey92" else "grey90", "not assessable" = NA_COL)[
                              c("mutated + deep deletion", "mutated", "deep deletion", if (has_low) "low support", "none",
                                if (!is.null(DET)) "not assessable")],
                 CCND1 = c(amplified = "#B2182B", none = "grey92")))
  leg <- setNames(lapply(seq_along(shown), function(i) if (i == 1) list(title = "Mutation (non-syn)", at = names(mcol), border = "grey50")
                                                       else list()), shown)
  leg$CDKN2A <- list(border = "grey50")
  ann <- do.call(HeatmapAnnotation, c(anns, list(
    col = cols, annotation_name_side = "left", annotation_name_gp = gpar(fontsize = 8), annotation_name_rot = 0,
    simple_anno_size = unit(3.2, "mm"), gap = unit(c(0.6, 2, rep(0.6, length(shown) + 1), 2, 0), "mm"),
    annotation_legend_param = leg, show_legend = c(TRUE, TRUE, seq_along(shown) == 1, TRUE, TRUE, FALSE))))
  chr_f <- factor(sub("chr", "", bins$chrom), levels = sub("chr", "", CHROMS))
  colnames(M) <- label_pt(colnames(M))
  ht <- Heatmap(M, name = CN_LEGEND, col = colorRamp2(c(-CN_LIM, 0, CN_LIM), c("#2166AC", "white", "#B2182B")),
                na_col = "grey85", cluster_rows = FALSE, cluster_columns = hc, column_dend_height = unit(2.2, "cm"),
                row_split = chr_f, row_title_rot = 0, row_title_gp = gpar(fontsize = 7), row_gap = unit(0.4, "mm"),
                column_split = K, column_title = NULL, column_gap = unit(0.8, "mm"),
                show_row_names = FALSE, column_names_gp = gpar(fontsize = 7), border = TRUE,
                bottom_annotation = ann, use_raster = TRUE, raster_device = "agg_png", raster_quality = 4,
                heatmap_legend_param = list(at = c(-CN_LIM, 0, CN_LIM), legend_height = unit(3, "cm")))
  src <- if (all(PP$cn_source %in% "CNVkit")) "CNVkit log2 ratio (not purity-corrected)" else
    "ASCAT log2(CN/ploidy) where the fit is plausible, else CNVkit log2 (*): the two scales differ"
  ttl <- sprintf("Copy number, %d tumors, 1 Mb bins; Ward clustering on autosomes, %d clusters (%s)\n%s%s%s%s%s",
                 ncol(M), K, k_how, src, if (nzchar(hpv_p)) paste0("; ", hpv_p) else "",
                 if (length(hidden)) paste0("\nNo tumor has a non-synonymous ", paste(hidden, collapse = "/"),
                                            " mutation", if (!is.null(DET)) " and all tumors are assessable", " (track not shown)") else "",
                 if (!is.null(DET)) sprintf("\nDark grey = not assessable: detection power < %g and no mutation seen (coverage_qc)", POWER_MIN) else "",
                 if (has_low) "\nTeal = low-support mutation (reads or one caller, not in the consensus)" else "")
  # cluster features underneath: wrapped lines with a colour key
  lines <- lapply(seq_len(nrow(desc)), function(i) strwrap(desc$text[i], 125))
  n_lines <- sum(lengths(lines)) + nrow(desc) + 1
  foot_in <- 0.4 + 0.16 * n_lines
  H <- 12 + foot_in
  open_fig("07c_cn_heatmap_clustered", width = 9.5, height = H)
  grid.newpage()
  pushViewport(viewport(y = 1, height = unit(12, "in"), just = "top"))
  draw(ht, column_title = ttl, column_title_gp = gpar(fontsize = 9), merge_legends = TRUE, newpage = FALSE,
       heatmap_legend_side = "right", annotation_legend_side = "right")
  popViewport()
  pushViewport(viewport(y = 0, height = unit(foot_in, "in"), just = "bottom"))
  y <- unit(1, "npc") - unit(0.15, "in")
  grid.text(paste("Cluster features: arm-level events in >= 50% of the cluster and >= 25 points more often than in the other tumors",
                  "(an arm counts when >= 50% of it is gained or lost)"),
            x = unit(0.3, "in"), y = y, just = c("left", "top"), gp = gpar(fontsize = 7.5, fontface = "bold"))
  y <- y - unit(0.22, "in")
  for (i in seq_len(nrow(desc))) {
    grid.rect(x = unit(0.3, "in"), y = y, width = unit(0.12, "in"), height = unit(0.12, "in"), just = c("left", "top"),
              gp = gpar(fill = cl_col[desc$cn_cluster[i]], col = NA))
    for (ln in lines[[i]]) {
      grid.text(ln, x = unit(0.5, "in"), y = y, just = c("left", "top"), gp = gpar(fontsize = 7.5))
      y <- y - unit(0.16, "in")
    }
    y <- y - unit(0.06, "in")
  }
  if (nzchar(common_txt)) grid.text(paste0("In >= 50% of every cluster: ", common_txt), x = unit(0.5, "in"), y = y,
                                    just = c("left", "top"), gp = gpar(fontsize = 7.5, fontface = "italic"))
  popViewport()
  close_fig(); msg("wrote 07c_cn_heatmap_clustered (", K, "clusters;", hpv_p, ")")
})

# 08 FGA vs TMB -----------------------------------------------------------
try_fig("08_fga_tmb", {
  d <- SUM[!is.na(fga) & !is.na(tmb_genome)]
  rho <- d[HPV != "unknown", .(lab = sprintf("%s: rho = %.2f", HPV[1], suppressWarnings(cor(fga, tmb_genome, method = "spearman")))), by = HPV]
  p <- ggplot(d, aes(fga, tmb_genome, colour = HPV)) + geom_point(size = 2.5) +
    ggrepel::geom_text_repel(aes(label = label_pt(patient)), size = 2.5, show.legend = FALSE) +
    scale_y_log10() + scale_colour_manual(values = HPV_COL) +
    labs(x = "fraction of genome altered", y = "mutations / Mb (genome)",
         title = "Copy-number burden vs mutation burden", subtitle = paste(rho$lab, collapse = "   "))
  save_pdf(p, "08_fga_vs_tmb", w = 7.5, h = 6)
})

# 09 breakpoint frequency -------------------------------------------------
try_fig("09_breakpoints", {
  if (!nrow(SV)) stop("no SVs")
  bp <- unique(rbind(SV[, .(patient, chrom, pos, class)], SV[, .(patient, chrom = chrom2, pos = pos2, class)]))
  bp[, bin := floor(pos / 1e6)]
  fq <- unique(bp[, .(patient, chrom, bin)])
  fq <- merge(fq, pairs[, .(patient, HPV)], by = "patient")
  n_grp <- pairs[, .N, by = HPV]
  fq <- fq[, .(n = .N), by = .(HPV, chrom, bin)]
  fq <- merge(fq, n_grp, by = "HPV")
  fq[, `:=`(pct = n / N, gx = genome_x(chrom, bin * 1e6 + 5e5))]
  top <- fq[, .(n = sum(n)), by = .(chrom, bin)][order(-n)][1:min(.N, 12)]
  gc_ <- copy(gene_coords)[gene %in% drivers$gene][, bin := floor((start + end) / 2e6)]
  top <- merge(top, gc_[, .(gene = paste(gene, collapse = ",")), by = .(chrom, bin)], by = c("chrom", "bin"), all.x = TRUE)
  top[, lab := paste0(chrom, ":", bin, "Mb", fifelse(is.na(gene), "", paste0(" (", gene, ")")))]
  top[, gx := genome_x(chrom, bin * 1e6 + 5e5)]
  wtab(fq, "breakpoint_frequency_1mb")
  p1 <- ggplot(fq, aes(gx, pct, fill = HPV)) + geom_col(width = 1e6, position = "identity", alpha = 0.7) + chrom_axis() +
    scale_fill_manual(values = HPV_COL) + scale_y_continuous(labels = scales::percent) +
    ggrepel::geom_text_repel(data = top, aes(gx, 0, label = lab), inherit.aes = FALSE, size = 2.6, nudge_y = 0.1,
                             direction = "x", angle = 90, segment.colour = "grey60") +
    labs(x = NULL, y = "patients with a breakpoint", title = "Somatic SV breakpoints (Manta PASS), 1 Mb bins")
  sc <- merge(SV_COUNT, pairs[, .(patient, HPV)], by = "patient")
  sc[, patient := factor(patient, levels = SUM[order(HPV, n_sv), patient])]
  p2 <- ggplot(sc, aes(patient, N, fill = class)) + geom_col() + facet_grid(~HPV, scales = "free_x", space = "free_x") +
    scale_fill_brewer(palette = "Set2", name = NULL) + labs(x = NULL, y = "somatic SVs") +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 7))
  save_pdf(p1 / p2, "09_breakpoint_frequency", w = 15, h = 9)
})

# 10 clonal vs subclonal --------------------------------------------------
try_fig("10_clonality", {
  ok <- PP[cn_source == "ASCAT" & !is.na(purity)]
  if (!nrow(ok)) stop("no ASCAT fits")
  s <- V[patient %in% ok$patient & !is.na(vaf) & (t_ref + t_alt) >= 8, .(vid, patient, chrom, start = pos, end = pos, t_ref, t_alt, vaf)]
  seg <- CN$seg[source == "ASCAT"]
  setkey(seg, patient, chrom, start, end); setkey(s, patient, chrom, start, end)
  s <- foverlaps(s, seg, nomatch = NULL)[, .(vid, patient, chrom, t_ref, t_alt, vaf, nMajor, nMinor, total)]
  s <- merge(s, ok[, .(patient, purity)], by = "patient")
  s <- merge(s, pairs[, .(patient, sex)], by = "patient")
  s[, cn_normal := fifelse(chrom == "chrX" & sex %in% c("XY", "M", "male"), 1, 2)]
  s <- s[total > 0]
  grid <- seq(0.01, 1, by = 0.01)
  ccf_one <- function(a, d, p, nt, nn, nmaj) {  # multiplicity by nearest copy number, then CCF posterior (flat prior)
    denom <- p * nt + nn * (1 - p)
    m <- min(max(1, round(a / d * denom / p)), max(1, nmaj))
    lik <- dbinom(a, d, pmin(grid * m * p / denom, 0.999)); post <- lik / sum(lik)
    c(ccf = grid[which.max(post)], p_clonal = sum(post[grid >= 0.95]) / sum(post),
      lo = grid[which(cumsum(post) >= 0.025)[1]], hi = grid[which(cumsum(post) >= 0.975)[1]], mult = m)
  }
  r <- s[, as.list(ccf_one(t_alt, t_alt + t_ref, purity, total, cn_normal, nMajor)), by = .(vid, patient)]
  r[, clonal := fifelse(p_clonal > 0.5 | hi >= 1, "clonal", "subclonal")]   # Landau 2013 / McGranahan 2015 style
  r <- merge(r, MAF[, .(vid, Hugo_Symbol, Variant_Classification, HGVSp_Short)], by = "vid", all.x = TRUE)
  r <- merge(r, pairs[, .(patient, HPV)], by = "patient")
  r[, driver := Hugo_Symbol %in% drivers$gene & Variant_Classification %in% NONSYN]
  wtab(r, "ccf_all_mutations")
  # QC: CCF distribution per patient should peak at 1 when purity/ploidy are right
  p1 <- ggplot(r, aes(ccf, fill = HPV)) + geom_histogram(binwidth = 0.05, boundary = 0) +
    facet_wrap(~patient, scales = "free_y", ncol = 6) + scale_fill_manual(values = HPV_COL) +
    labs(x = "cancer cell fraction", y = "SNV/indels", title = "CCF of all mutations (clonal peak at 1 = purity/ploidy fit OK)") +
    theme(strip.text = element_text(size = 7))
  save_pdf(p1, "10_ccf_per_patient", w = 13, h = 2 + 1.6 * ceiling(nrow(ok) / 6))
  dr <- r[driver == TRUE]
  if (nrow(dr)) {
    dr[, lab := paste(patient, HGVSp_Short)]
    gene_ord <- dr[, .N, by = Hugo_Symbol][order(-N), Hugo_Symbol]
    p2 <- ggplot(dr, aes(factor(Hugo_Symbol, levels = gene_ord), ccf, colour = clonal, shape = HPV)) +
      geom_linerange(aes(ymin = lo, ymax = hi), position = position_dodge2(width = 0.6), alpha = 0.4) +
      geom_point(position = position_dodge2(width = 0.6), size = 2.3) +
      scale_colour_manual(values = c(clonal = "#1B7837", subclonal = "#C51B7D")) +
      labs(x = NULL, y = "CCF (95% interval)", title = "Driver mutations: clonal vs subclonal") +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"))
    fr <- rbind(r[, .(set = "all mutations", clonal_frac = mean(clonal == "clonal")), by = .(patient, HPV)],
                r[driver == TRUE, .(set = "drivers", clonal_frac = mean(clonal == "clonal")), by = .(patient, HPV)])
    p3 <- ggplot(fr, aes(set, clonal_frac, colour = HPV)) + geom_boxplot(outlier.shape = NA) +
      geom_point(position = position_jitterdodge(jitter.width = 0.1), size = 1.8) + scale_colour_manual(values = HPV_COL) +
      labs(x = NULL, y = "fraction clonal", title = "Clonal fraction per patient")
    save_pdf(p2 / p3 + plot_layout(heights = c(1.4, 1)), "10b_driver_clonality", w = 11, h = 9)
  }
  msg("clonality: tumour depth ~22x gives wide CCF intervals; treat subclonal calls as tentative")
})

# 11 circos per patient ---------------------------------------------------
try_fig("11_circos", {
  suppressPackageStartupMessages(library(circlize))
  cyto <- as.data.frame(chrom_len[, .(chrom, start = 0, end = len)])
  hpv_int <- if (nzchar(opt$hpv) && file.exists(file.path(opt$hpv, "hpv_integrations.tsv"))) fread(file.path(opt$hpv, "hpv_integrations.tsv")) else NULL
  if (!is.null(hpv_int)) hpv_int <- hpv_int[grepl("papilloma", hpv_type, ignore.case = TRUE)]
  sv_col <- c(DEL = "#2166AC", DUP = "#B2182B", INV = "#1B7837", INS = "#8073AC", TRA = "#E08214", `BND (intra)` = "#878787")
  draw <- function(p) {
    circos.clear(); circos.par(start.degree = 90, gap.degree = c(rep(1, nrow(cyto) - 1), 5), track.margin = c(0.005, 0.005),
                               cell.padding = c(0, 0, 0, 0))
    circos.genomicInitialize(cyto, plotType = c("axis", "labels"), axis.labels.cex = 0.3, labels.cex = 0.7)
    # track 1: rainfall (log10 inter-mutation distance)
    s <- V[patient == p & vtype == "SNP"][order(chrom, pos)]
    s[, imd := log10(pmax(c(NA, diff(pos)), 1)), by = chrom]
    s <- s[!is.na(imd)]
    cls <- paste0(s$ref, ">", s$alt); fl <- s$ref %in% c("A", "G")
    cls[fl] <- paste0(chartr("ACGT", "TGCA", s$ref[fl]), ">", chartr("ACGT", "TGCA", s$alt[fl]))
    s[, col := SBS6_COL[cls]]
    circos.genomicTrack(as.data.frame(s[, .(chrom, start = pos, end = pos, imd, col)]), ylim = c(0, 7), track.height = 0.12,
      panel.fun = function(region, value, ...) circos.genomicPoints(region, value, numeric.column = 1, pch = 16, cex = 0.25,
                                                                    col = value[[2]]))
    # track 2: copy number
    sg <- CN$seg[patient == p]
    v <- if (sg$source[1] == "ASCAT") pmin(sg$total, 8) else pmin(pmax(sg$log2r, -2), 2)
    yl <- if (sg$source[1] == "ASCAT") c(0, 8) else c(-2, 2)
    base <- if (sg$source[1] == "ASCAT") max(1, round(PP[patient == p, ploidy])) else 0
    cnd <- as.data.frame(sg[, .(chrom, start, end, v = v)])
    circos.genomicTrack(cnd, ylim = yl, track.height = 0.12, panel.fun = function(region, value, ...) {
      circos.genomicRect(region, value, ytop.column = 1, ybottom = base,
                         col = ifelse(value[[1]] > base, "#B2182B", ifelse(value[[1]] < base, "#2166AC", "grey70")), border = NA)
    })
    # driver labels (mutated or amp/homdel)
    hits <- unique(c(MAF[Tumor_Sample_Barcode == p & Variant_Classification %in% NONSYN & Hugo_Symbol %in% drivers$gene, Hugo_Symbol],
                     cn_genes[patient == p, gene]))
    # links: SVs (+ HPV integrations when available)
    sv <- SV[patient == p]
    if (nrow(sv)) {
      big <- sv[class %in% c("TRA", "BND (intra)") | abs(pos2 - pos) > 1e6]
      if (nrow(big)) circos.genomicLink(as.data.frame(big[, .(chrom, pos, pos)]), as.data.frame(big[, .(chrom2, pos2, pos2)]),
                                        col = adjustcolor(sv_col[big$class], 0.7), lwd = 0.7)
    }
    gl <- gene_coords[gene %in% hits, .(chrom, start, end, label = gene, col = "black")]
    if (!is.null(hpv_int)) {   # tumor integration sites as purple "HPV" labels
      hp <- hpv_int[patient == p & (!"sample" %in% names(hpv_int) | sample == "tumor") & chrom %in% CHROMS]
      if (nrow(hp)) gl <- rbind(gl, unique(hp[, .(chrom, start = pos, end = pos, label = "HPV", col = "#7B3294")]))
    }
    if (nrow(gl)) circos.genomicLabels(as.data.frame(gl[, .(chrom, start, end, label)]), labels.column = 4, side = "inside",
                                       cex = 0.55, col = gl$col, line_col = gl$col, connection_height = mm_h(2))
    title(sprintf("%s (%s) - SNVs %d, SVs %d, CN: %s", p, pairs[patient == p, HPV], nrow(V[patient == p]), nrow(sv), sg$source[1]), cex.main = 0.9)
    legend("bottomleft", legend = names(sv_col), col = sv_col, lwd = 2, cex = 0.55, bty = "n", title = "SV (>1 Mb or TRA)")
    if (is.null(hpv_int)) mtext("HPV integration sites: placeholder (HPV analysis not run)", side = 1, cex = 0.6, col = "grey50")
  }
  open_fig("11_circos_all", width = 8, height = 8)
  for (p in PATIENT_ORDER) if (p %in% CN$seg$patient) try(draw(p))
  close_fig(); circos.clear(); msg("wrote 11_circos_all.pdf")
})

# 12 HPV+ vs HPV- comparison panel -----------------------------------------
try_fig("12_hpv_comparison", {
  d <- copy(SUM)
  if (!is.null(SIG)) {
    sg <- SIG$contrib[, .(apobec = sum(mutations[signature %in% c("SBS2", "SBS13")]) / sum(mutations),
                          tobacco = sum(mutations[signature %in% c("SBS4", "SBS92")]) / sum(mutations),
                          clock = sum(mutations[signature %in% c("SBS1", "SBS5", "SBS40")]) / sum(mutations)), by = patient]
    d <- merge(d, sg, by = "patient", all.x = TRUE)
  }
  ps <- list(hpv_box(d, "tmb_genome", "mutations / Mb", log = TRUE) + ggtitle("TMB"),
             hpv_box(d, "fga", "fraction genome altered") + ggtitle("CN burden (FGA)"),
             hpv_box(d, "loh_frac", "fraction genome LOH (ASCAT)") + ggtitle("LOH"),
             hpv_box(d[, n_sv := n_sv + 1], "n_sv", "somatic SVs + 1", log = TRUE) + ggtitle("SV burden"),
             hpv_box(d, "ploidy", "ploidy (ASCAT)") + ggtitle("Ploidy"))
  if ("apobec" %in% names(d)) ps <- c(ps, list(hpv_box(d, "apobec", "SBS2+SBS13 fraction") + ggtitle("APOBEC"),
                                               hpv_box(d, "tobacco", "SBS4+SBS92 fraction") + ggtitle("Tobacco"),
                                               hpv_box(d, "clock", "SBS1+SBS5+SBS40 fraction") + ggtitle("Clock-like")))
  save_pdf(wrap_plots(ps, ncol = 4), "12_hpv_pos_vs_neg_burden", w = 14, h = 7.5)

  # drivers: % altered per HPV group, Fisher test
  alt <- unique(rbind(MAF[Variant_Classification %in% NONSYN & Hugo_Symbol %in% drivers$gene, .(patient = Tumor_Sample_Barcode, gene = Hugo_Symbol, type = "mutation")],
                      cn_genes[, .(patient, gene, type = fifelse(state == "amp", "amplification", "deep deletion"))]))
  alt <- merge(alt, pairs[, .(patient, HPV)], by = "patient")[HPV != "unknown"]
  n <- pairs[HPV != "unknown", .N, by = HPV]
  any_alt <- unique(alt[, .(patient, gene, HPV)])
  st <- any_alt[, .N, by = .(gene, HPV)]
  st <- merge(CJ(gene = unique(st$gene), HPV = n$HPV), st, all.x = TRUE)[is.na(N), N := 0L]
  st <- merge(st, n[, .(HPV, total = N)], by = "HPV")
  pv <- st[, {
    a <- N[HPV == "HPV+"]; b <- total[HPV == "HPV+"]; c <- N[HPV == "HPV-"]; e <- total[HPV == "HPV-"]
    .(p = if (length(a) && length(c)) fisher.test(matrix(c(a, b - a, c, e - c), 2))$p.value else NA_real_)
  }, by = gene]
  st <- merge(st, pv, by = "gene")
  st[, pct := N / total]
  ord <- st[, .(m = max(pct)), by = gene][order(m), gene]
  st[, gene_lab := factor(gene, levels = ord)]
  wtab(st, "driver_frequency_by_hpv")
  bytype <- merge(alt[, .N, by = .(gene, HPV, type)], n[, .(HPV, total = N)], by = "HPV")
  bytype[, gene_lab := factor(gene, levels = ord)]
  pl <- ggplot(bytype, aes(N / total, gene_lab, fill = type)) + geom_col() + facet_grid(~HPV) +
    scale_fill_manual(values = c(mutation = "#4D4D4D", amplification = "#B2182B", `deep deletion` = "#2166AC"), name = NULL) +
    scale_x_continuous(labels = scales::percent) +
    geom_text(data = unique(st[, .(gene_lab, p)]), aes(x = Inf, y = gene_lab,
              label = ifelse(p < 0.05, sprintf("p=%.2g", p), "")), inherit.aes = FALSE, hjust = 1.1, size = 2.6) +
    labs(x = "patients altered", y = NULL, title = "Driver alterations by HPV status (Fisher p < 0.05 shown; exploratory, uncorrected)") +
    theme(axis.text.y = element_text(face = "italic"))
  save_pdf(pl, "12b_hpv_pos_vs_neg_drivers", w = 10, h = 2 + 0.25 * length(ord))
  if (exists("MAFOBJ")) {
    m <- MAFOBJ
    sp <- lapply(c("HPV+", "HPV-"), function(g) subsetMaf(m, tsb = pairs[HPV == g, patient], verbose = FALSE))
    if (all(sapply(sp, function(x) nrow(x@data) > 0))) {
      cmp <- mafCompare(sp[[1]], sp[[2]], m1Name = "HPV+", m2Name = "HPV-", minMut = 2)
      open_fig("12c_hpv_forest", width = 8, height = 6)
      try(forestPlot(cmp, pVal = 0.1))
      g <- intersect(drivers$gene, getGeneSummary(m)$Hugo_Symbol)[1:min(15, length(intersect(drivers$gene, getGeneSummary(m)$Hugo_Symbol)))]
      try(coOncoplot(sp[[1]], sp[[2]], m1Name = "HPV+", m2Name = "HPV-", genes = g, removeNonMutated = FALSE))
      close_fig()
    }
  }
})

# 13-14 HPV read-based figures (placeholders until the HPV analysis exists) --
hpv_placeholder <- function(name, title, expect) {
  p <- ggplot() + annotate("text", x = 0, y = 0.2, label = title, size = 6, fontface = "bold") +
    annotate("text", x = 0, y = -0.2, label = paste("PLACEHOLDER: HPV analysis not run yet.\nExpected input:", expect),
             size = 3.5, colour = "grey30") + xlim(-1, 1) + ylim(-1, 1) + theme_void()
  save_pdf(p, name, w = 10, h = 5)
}
HPVDIR <- if (nzchar(opt$hpv)) opt$hpv else NA
try_fig("13_hpv_integration_map", {
  f <- file.path(HPVDIR, "hpv_integrations.tsv")
  if (is.na(HPVDIR) || !file.exists(f)) {
    hpv_placeholder("13_hpv_integration_map", "HPV integration sites across the genome",
                    "hpv/hpv_integrations.tsv: patient, chrom, pos, hpv_type, hpv_pos, support (reads)")
  } else {
    hi <- fread(f)[grepl("papilloma", hpv_type, ignore.case = TRUE)]   # the table also holds other viruses (HIV-1 vector contaminant)
    hi[, gx := genome_x(chrom, pos)]
    hi <- merge(hi, pairs[, .(patient, HPV)], by = "patient", all.x = TRUE)
    g <- gene_coords[, .(chrom, start = start - 5e4, end = end + 5e4, gene)]; setkey(g, chrom, start, end)
    q <- hi[, .(chrom, start = pos, end = pos, k = .I)]; setkey(q, chrom, start, end)
    near <- foverlaps(q, g, nomatch = NULL)[, .(gene = paste(unique(gene), collapse = ",")), by = k]
    hi[near$k, gene := near$gene]
    wtab(hi, "hpv_integrations_annotated")
    if (!"sample" %in% names(hi)) hi[, sample := "tumor"]
    p1 <- ggplot(hi, aes(gx, factor(patient, levels = rev(PATIENT_ORDER)), size = support, colour = hpv_type, shape = sample)) +
      geom_point(alpha = 0.8, position = position_nudge(y = ifelse(hi$sample == "normal", -0.25, 0))) + chrom_axis() +
      scale_shape_manual(values = c(tumor = 16, normal = 4)) +
      labs(x = NULL, y = NULL, title = "HPV integration breakpoints (gene within 50 kb labelled; x = found in adjacent normal)") +
      ggrepel::geom_text_repel(aes(label = gene), size = 2.3, show.legend = FALSE)
    p2 <- ggplot(hi, aes(hpv_pos, fill = hpv_type)) + geom_histogram(binwidth = 250) +
      labs(x = "position in HPV genome (bp; E6/E7 ~ 80-860, E1/E2 ~ 860-3850 for HPV16)", y = "breakpoints",
           title = "Where the viral genome is broken (E1/E2 disruption expected)")
    save_pdf(p1 / p2 + plot_layout(heights = c(2, 1)), "13_hpv_integration_map", w = 14, h = 9)
  }
})
try_fig("14_hpv_reads", {
  f <- file.path(HPVDIR, "hpv_summary.tsv")
  if (is.na(HPVDIR) || !file.exists(f)) {
    hpv_placeholder("14_hpv_reads_vs_clinical", "HPV reads (WGS) vs clinical HPV status",
                    "hpv/hpv_summary.tsv: patient, sample (tumor/normal), hpv_type, hpv_reads, total_reads, n_integrations")
  } else {
    hs <- fread(f); hs[, rpm := hpv_reads / total_reads * 1e6]
    hs <- merge(hs, pairs[, .(patient, HPV)], by = "patient", all.x = TRUE)
    # WGS call from HPV copies per cell (not just "any HPV read": cross-sample traces of 0.1-1 copies occur
    # in some batch-1 samples, and some normals carry a different HPV type than their tumor). NA = no result for that CRAM
    MINC <- as.numeric(opt$hpv_min_copies); DRVC <- as.numeric(opt$hpv_driven_copies)
    hs[, copies := suppressWarnings(as.numeric(hpv_copies_per_genome))]
    hs[, wgs_tier := fcase(is.na(copies), NA_character_, hpv_type == "none" | copies == 0, "none",
                           copies >= DRVC, "HPV+ (high)", copies >= MINC, "HPV+ (low)", default = "trace")]
    hs[, wgs_hpv := ifelse(is.na(wgs_tier), NA, wgs_tier %in% c("HPV+ (high)", "HPV+ (low)"))]
    conc <- dcast(hs, patient + HPV ~ sample, value.var = "wgs_hpv")
    conc <- merge(conc, hs[sample == "tumor", .(patient, tumor_tier = wgs_tier, tumor_type = hpv_type, tumor_copies = hpv_copies_per_genome,
                                                tumor_integrations = n_integrations)], by = "patient", all.x = TRUE)
    if ("tumor" %in% names(conc)) conc[, agreement := fcase(HPV == "unknown" | is.na(tumor), "no call",
                                                         (HPV == "HPV+") == tumor, "agrees", default = "DISAGREES")]
    wtab(conc, "hpv_wgs_vs_clinical")
    if ("agreement" %in% names(conc)) msg("HPV WGS vs clinical:", paste(names(table(conc$agreement)), table(conc$agreement), collapse = ", "))
    p1 <- ggplot(hs, aes(HPV, rpm + 0.01, colour = hpv_type, shape = sample)) + geom_jitter(width = 0.15, size = 2.5) +
      scale_y_log10() + labs(x = "clinical HPV status", y = "HPV reads per million + 0.01", title = "Viral load vs clinical status")
    p2 <- ggplot(hs[sample == "tumor"], aes(factor(patient, levels = PATIENT_ORDER), n_integrations, fill = hpv_type)) +
      geom_col() + labs(x = NULL, y = "integration sites") + theme(axis.text.x = element_text(angle = 90, size = 7))
    save_pdf(p1 | p2, "14_hpv_reads_vs_clinical", w = 13, h = 5)
  }
})

msg("done:", OUT)
