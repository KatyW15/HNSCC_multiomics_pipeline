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
#               clonality (21-22) is then skipped. auto: ASCAT where its fit passes the checks below, CNVkit
#               otherwise (mixes two scales; only for when ASCAT fits are trustworthy for most tumors)    [cnvkit]
#   max_homdel_mb= an ASCAT fit with more than this many Mb at total copy number 0 is rejected as implausible [20]
#   coverage=   coverage_qc output (folder or cds_pair_gene.tsv). Driver genes with < callable_min % of coding bases
#               callable in a tumor (tumor >= 10x and normal >= 6x) and no driver mutation found there are drawn as
#               "low coverage" (not wild type) in 01_oncoplot_drivers, 02b_oncoplot_top_mutated and the
#               14_cn_heatmap_clustered mutation tracks; tables/driver_detectability.tsv. Only genes whose
#               driver-list alteration includes "mut" are masked (amplification-only genes come from CN). In
#               02b_oncoplot_top_mutated only the genes coverage_qc profiled can be masked (see its always_genes.txt);
#               the rest are drawn unhatched and named in the caption. optional
#   callable_min= % of a gene's coding bases that must be callable for coverage=                           [50]
#   sig_label_min= in 08/09, name a signature only if it reaches this fraction of a tumor's SNVs (or is a
#               signature of interest reaching 5%); the rest are pooled as "other"                         [0.15]
#   lowsupport= low-support mutations (tp53_check output: folder or <batch>_tp53_low_support.tsv; columns patient,
#               gene, ...). Coding mutations the consensus misses but the reads support weakly (>= 2 tumor alt reads,
#               none in the normal). Drawn as their own "Low support" mark in 01_oncoplot_drivers and the
#               14_cn_heatmap_clustered tracks;
#               never counted as altered, in TMB, signatures or any other figure; tables/low_support_mutations.tsv. optional
#   onco_order= sample order in 01_oncoplot_drivers: tmb (coding TMB, highest first), hpv_tmb (HPV- then HPV+, each
#               by TMB) or waterfall (maftools' sort: HPV groups, then by alteration pattern)                     [tmb]
#   onco_palette= colours of 01_oncoplot_drivers: maftools (one colour per mutation type, maftools defaults),
#               cbioportal (mutation classes in cBioPortal's colours) or okabe (mutation classes, Okabe-Ito
#               colour-blind-safe colours). The class palettes group mutation types into missense / truncating /
#               splice / in-frame; a tumor with several mutations in a gene takes the most severe class   [okabe]
#   onco_hpv=   HPV track colours with a class palette: indigo_sand, greys or purples      [okabe: purple / light grey]
#   only=       redraw only these figures (':'- or ','-separated try_fig names, e.g. only=01_oncoplot); tables from
#               skipped figures are not rewritten. Default: all
#   cn_k=       number of copy-number clusters in 14_cn_heatmap_clustered. auto: the k (2-6) whose clusters are
#               most stable when 20% of tumors are left out (200 resamples), among k with no cluster smaller
#               than max(3, 10% of tumors); see tables/cn_k_selection.tsv. Or a number              [auto]
#
# Copy number: ASCAT (purity/ploidy corrected) when it produced a plausible fit, CNVkit log2 otherwise. Rejected:
# purity 0 (ASCAT failed), purity >= 0.99 (ASCAT's "no aberrations found"), and fits with more than max_homdel_mb
# of homozygous deletion (ploidy set too low, so every relative loss becomes CN 0). Fallback samples are marked * .
# Clonality needs a real ASCAT fit, so those samples are left out of the clonal/subclonal figures.
# The CN heatmap gives each 1 Mb bin the length-weighted log2 and the state covering most of the bin.
#
# Outputs: out/<NN>_<name>.pdf figures numbered 01-23 (plus 02b), out/tables/*.tsv (every number plotted),
# out/circos/<patient>.pdf. The figures, in order:
#   01 oncoplot_drivers (main)      08 sbs_exposures_counts     15 fga_vs_tmb
#   02 oncoplot_top_oncogenic       09 sbs_exposures_fraction   16 breakpoint_frequency
#   02b oncoplot_top_mutated        10 tobacco_indicators       17 circos_all
#   03 lollipops                    11 rainfall                 18 hpv_pos_vs_neg_burden
#   04 oncoplot_circrna_biogenesis  12 apobec_vs_hpv            19 hpv_pos_vs_neg_drivers
#   05 tcga_compare                 13 cn_heatmap               20 hpv_cooncoplot
#   06 tmb                          14 cn_heatmap_clustered     21 hpv_integration_map
#   07 sbs96_profiles                                           22 ccf_per_patient, 23 driver_clonality
# 22-23 need an ASCAT fit (cn=auto) and are not produced for batch1_final.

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
            hpv = "", oncokb = "", genome_mb = "auto", exome_mb = "38", amp_ratio = "2", formats = "pdf", note = "", cn = "cnvkit", max_homdel_mb = "20", cn_k = "auto", coverage = "", callable_min = "50", lowsupport = "",
            hpv_min_copies = "1.5", hpv_driven_copies = "5", only = "", onco_order = "tmb", onco_palette = "okabe", onco_hpv = "",
            sig_label_min = "0.15", biogenesis = "")
for (a in args) { kv <- regmatches(a, regexpr("=", a), invert = TRUE)[[1]]; opt[[kv[1]]] <- kv[2] }
if (!nzchar(opt$biogenesis)) {   # same default as wgs_report/build_report.R
  cand <- file.path(script_dir, c("../docs/circrna_biogenesis_genes.csv", "../circrna_biogenesis_genes.csv",
                                  "circrna_biogenesis_genes.csv"))
  opt$biogenesis <- c(cand[file.exists(cand)], "")[1]
}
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
save_pdf <- function(p, name, w = 10, h = 6, caption = NULL) {
  cap <- paste(c(caption, if (nzchar(NOTE)) NOTE), collapse = "\n")
  if (nzchar(cap))   # wrap to the page: ~13 characters per inch at 9 pt, keeping the author's own line breaks
    cap <- paste(unlist(lapply(strsplit(cap, "\n", fixed = TRUE)[[1]], strwrap, width = max(60, floor(w * 11)))), collapse = "\n")
  if (nzchar(cap)) p <- p + patchwork::plot_annotation(caption = cap,
                                                       theme = theme(plot.caption = element_text(hjust = 0, size = 9, colour = "grey25")))
  f <- if (FMT == "pdf") file.path(OUT, paste0(name, ".pdf")) else file.path(OUT, "png", paste0(name, ".png"))
  ggsave(f, p, width = w, height = h, limitsize = FALSE, dpi = 200); msg("wrote", f)
}
try_fig <- function(name, expr) {  # one failing figure must not stop the others; runs once per format
  if (nzchar(opt$only) && !name %in% strsplit(opt$only, "[:,]")[[1]]) return(invisible())
  e <- substitute(expr)
  for (f in FORMATS) {
    assign("FMT", f, envir = .GlobalEnv)
    tryCatch(eval(e, envir = .GlobalEnv), error = function(err) {
      while (dev.cur() > 1) close_fig()   # close a device left open by the failure
      msg("FAILED", name, paste0("(", f, "):"), conditionMessage(err))
    })
  }
}

HPV_COL <- c("HPV+" = "#54278F", "HPV-" = "#BDBDBD", "unknown" = "grey60")   # chosen 2026-12-11 (purple / light grey), every figure
PAL01 <- list(   # class palettes (validated with the dataviz palette checks against their background, all pairs)
  cbioportal = list(bg = "#e4e8eb", low_name = "Teal", hpv = c("HPV+" = "#7B3294", "HPV-" = "#E66101"),
                    cols = c(Missense = "#008000", Truncating = "#000000", Splice = "#E5802B", `In-frame` = "#8E5BB0",
                             Amp = "#FF0000", Del = "#0000FF", `Low support` = "#80CDC1")),
  okabe      = list(bg = "#e4e8eb", low_name = "Light blue", hpv = c("HPV+" = "#54278F", "HPV-" = "#BDBDBD"),
                    cols = c(Missense = "#009E73", Truncating = "#882255", Splice = "#E69F00", `In-frame` = "#CC79A7",
                             Amp = "#D55E00", Del = "#0072B2", `Low support` = "#56B4E9")))
PAL01$maftools <- list(bg = "#e4e8eb", low_name = "Light blue", hpv = HPV_COL[c("HPV+", "HPV-")], cols = NULL)
# HPV ORF maps, for the integration-site schematic (figure 20). Coordinates are the reference each VIRUSBreakend
# call was made against, taken from the GenBank records (2026-12-15):
#   HPV16  NC_001526.4 (7906 bp) - the current RefSeq, which starts inside E1, so E6/E7 sit at the END, not at ~83.
#   HPV33  NC_001528.1 (7909 bp). The batch used three HPV33 isolates (HQ537690.1, HQ537694.1, LR862077.1); their
#          E6-E5 coordinates are identical and L2/L1 differ by <= 3 bp, so one map is accurate for all three.
# E4 lies inside E2 (HPV16 E1^E4 join(1..16,2494..2756); HPV33 E4 3326-3577) and is left off for legibility.
HPV_ORF <- rbindlist(list(
  data.table(hpv = "HPV16", len = 7906, gene = c("E1", "E2", "E5", "L2", "L1", "URR", "E6", "E7"),
             start = c(1, 1892, 2986, 3373, 4775, 6293, 7125, 7604),
             end   = c(1950, 2989, 3237, 4794, 6292, 7124, 7601, 7900)),
  data.table(hpv = "HPV33", len = 7909, gene = c("E6", "E7", "E1", "E2", "E5", "L2", "L1", "URR"),
             start = c(109, 573, 879, 2749, 3854, 4210, 5594, 7094),
             end   = c(558, 866, 2813, 3810, 4081, 5613, 7093, 7909))))
HPV_ORF[, cls := fcase(gene %in% c("E6", "E7"), "E6/E7 (oncogenes)", gene == "URR", "URR (control region)",
                       grepl("^L", gene), "L1/L2 (capsid)", default = "E1/E2/E5 (early)")]
HPV_ORF_COL <- c("E6/E7 (oncogenes)" = "#54278F", "E1/E2/E5 (early)" = "#9E9AC8",
                 "L1/L2 (capsid)" = "#BDBDBD", "URR (control region)" = "#EFEFEF")
HPV_TYPE_COL <- c(HPV16 = "#54278F", HPV33 = "#9E9AC8")   # same purple family as HPV+ in figure 01
hpv_short <- function(x) fcase(grepl("16", x), "HPV16", grepl("33", x), "HPV33", default = as.character(x))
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
CALLABLE_MIN <- as.numeric(opt$callable_min)
DET <- if (nzchar(opt$coverage)) read_detectability(opt$coverage, CALLABLE_MIN) else NULL
if (!is.null(DET)) {
  DET <- DET[patient %in% pairs$patient]
  msg("detectability:", DET[gene %in% drivers$gene, sum(!assessable)], "of", DET[gene %in% drivers$gene, .N],
      "tumor x driver-gene combinations with <", CALLABLE_MIN, "% of coding bases callable")
  if (!nrow(DET)) msg("WARNING: no patient in", opt$coverage, "matches pairs.tsv")
  wtab(DET[gene %in% c(drivers$gene, "TERT_promoter")][order(gene, patient)], "driver_detectability")
  # coding-sequence coverage limits mutation calls only; genes that matter by amplification alone (CCND1, EGFR, ...)
  # come from copy-number segments and are never masked
  DET[gene %in% drivers[!grepl("mut", alteration), gene], assessable := TRUE]
}
NA_COL <- "white"     # "low coverage": white = no information, as in cBioPortal's "not profiled"
ONCO_BG <- "#cfd6db"   # oncoprint background (assessed, no alteration): darker than maftools' default so white stands out
NA_BORDER <- "grey55"
# ---- oncoprint drawing, shared by the driver oncoprint and the top-mutated-genes figure -------------------
hatch_rect <- function(x, y, w, h) {   # white box, grey border, grey diagonal lines (clipped to the box)
  grid::pushViewport(grid::viewport(x, y, w, h, clip = "on"))
  grid::grid.rect(gp = grid::gpar(fill = NA_COL, col = NA))
  k <- seq(-1, 1, by = 0.3)
  grid::grid.segments(k, 0, k + 1, 1, gp = grid::gpar(col = NA_BORDER, lwd = 0.7))
  grid::popViewport()
  grid::grid.rect(x, y, w, h, gp = grid::gpar(fill = NA, col = NA_BORDER, lwd = 0.8))
}
LOWSUP_SFX <- " (low support)"          # type name: "<class> (low support)"
pale <- function(hex, keep = 0.45) {    # low-saturation version of a class colour (mixed toward white)
  m <- grDevices::col2rgb(hex)
  grDevices::rgb(t(255 - (255 - m) * keep), maxColorValue = 255)
}
lowsup_rect <- function(x, y, w, h, fill) {   # inset box + grey border: weaker evidence, independent of hue
  grid::grid.rect(x, y, w * 0.62, h * 0.60, gp = grid::gpar(fill = fill, col = NA_BORDER, lwd = 0.8))
}
cell_fun <- function(x, y, w, h, v) {   # one cell: every alteration fills the cell; a mutation in a cell that
  # also has a copy-number event is drawn as a band across its middle, so both stay visible.
  # Reads the globals cols01 / cn_types / mut_types / ONCO_BG set by onco_pieces() for the figure being drawn.
  grid::grid.rect(x, y, w * 0.92, h * 0.88, gp = grid::gpar(fill = ONCO_BG, col = NA))
  if (isTRUE(v["Low coverage"])) {
    hatch_rect(x, y, w * 0.92, h * 0.88); return(invisible())
  }
  low_on <- if (exists("low_types")) low_types[v[low_types]] else character()
  cn_on <- cn_types[v[cn_types]]; mut_on <- mut_types[v[mut_types]]
  if (length(cn_on)) grid::grid.rect(x, y, w * 0.92, h * 0.88, gp = grid::gpar(fill = cols01[cn_on[1]], col = NA))
  if (length(mut_on)) grid::grid.rect(x, y, w * 0.92, h * if (length(cn_on)) 0.36 else 0.88,
                                      gp = grid::gpar(fill = cols01[mut_on[1]], col = NA))
  if (length(low_on) && !length(mut_on)) lowsup_rect(x, y, w * 0.92, h * 0.88, cols01[low_on[1]])
}
# VEP consequence -> mutation class shown in the oncoprint; several mutations in one cell -> the most severe
onco_cls <- function(v) data.table::fcase(
  v %in% c("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Translation_Start_Site",
           "Nonstop_Mutation"), "Truncating",
  v == "Splice_Site", "Splice",
  v %in% c("In_Frame_Del", "In_Frame_Ins"), "In-frame",
  default = "Missense")
ONCO_SEV <- c("Truncating", "Splice", "Missense", "In-frame")
onco_pieces <- function(ev_all, genes, s_order, vc) {
  # one Boolean matrix per alteration type, plus the colours, legend glyphs and legend order for this figure.
  # Assigns cols01/cn_types/mut_types globally because cell_fun() reads them (ComplexHeatmap calls it per cell).
  types <- unique(ev_all$type)
  mats <- setNames(lapply(types, function(t) {
    mm <- matrix(FALSE, length(genes), length(s_order), dimnames = list(genes, s_order))
    e <- ev_all[type == t]; mm[cbind(match(e$gene, genes), match(e$patient, s_order))] <- TRUE; mm
  }), types)
  low_types <- grep(LOWSUP_SFX, types, fixed = TRUE, value = TRUE)
  cn_types <- intersect(c("Amp", "Del", "Low support"), types)
  mut_types <- setdiff(types, c(cn_types, low_types, "Low coverage"))
  assign("low_types", low_types, envir = .GlobalEnv)
  cols01 <- vc[types]; cols01[is.na(cols01)] <- "grey50"
  cols01 <- ifelse(nchar(cols01) == 9, substr(cols01, 1, 7), cols01)   # drop maftools' alpha suffix (#RRGGBBFF) only
  assign("cols01", cols01, envir = .GlobalEnv)
  assign("cn_types", cn_types, envir = .GlobalEnv); assign("mut_types", mut_types, envir = .GlobalEnv)
  leg_graphics <- lapply(setNames(types, types), function(t) function(x, y, w, h)
    if (t == "Low coverage") hatch_rect(x, y, w * 0.9, h * 0.9) else
      if (t %in% low_types) lowsup_rect(x, y, w * 0.9, h * 0.9, cols01[[t]]) else
        grid::grid.rect(x, y, w * 0.9, h * 0.9, gp = grid::gpar(fill = cols01[[t]], col = NA)))
  list(mats = mats, types = types,
       leg_graphics = leg_graphics,
       leg_order = c(intersect(names(vc), mut_types), setdiff(mut_types, names(vc)), cn_types,
                     low_types[order(match(sub(LOWSUP_SFX, "", low_types, fixed = TRUE), ONCO_SEV))],
                     intersect("Low coverage", types)))
}
LOW_COL <- "#56B4E9"  # light blue (Okabe-Ito sky; chosen 2026-12-11): "low support" mutation (not in the consensus; few reads) in the oncoprint and the 14_cn_heatmap_clustered tracks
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
  # cls = the mutation class (as in the oncoprint legend), so a low-support cell can carry its class colour.
  # Rows whose consequence the tp53_check output does not give are "Unclassified" (annotate_low_support.py fills them).
  if (is.null(LOWS) || !nrow(LOWS)) return(data.table(gene = character(), patient = character(), cls = character()))
  L <- copy(LOWS)
  cons <- if ("consequence" %in% names(L)) L$consequence else rep(NA_character_, nrow(L))
  vt <- data.table::fcase(nchar(L$ref) == nchar(L$alt), "SNP",
                          nchar(L$ref) > nchar(L$alt), "DEL", default = "INS")
  L[, cls := fifelse(is.na(cons) | cons == "", NA_character_,
                     onco_cls(vep_to_maf_class(cons, vt, L$ref, L$alt)))]
  L <- L[, .(cls = if (all(is.na(cls))) "Unclassified" else
               ONCO_SEV[min(match(cls[!is.na(cls)], ONCO_SEV))]), by = .(gene, patient)]
  L[!confirmed, on = c("gene", "patient")]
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
chrom_axis <- function(chroms = CHROMS) {  # x axis for genome-wide plots (chroms: drop e.g. chrX when it has no data)
  cl <- chrom_len[chrom %in% chroms]
  list(scale_x_continuous(breaks = cl[, offset + len / 2], labels = sub("chr", "", cl$chrom), expand = c(0, 0),
                          limits = c(min(cl$offset), max(cl$offset + cl$len))),
       geom_vline(xintercept = cl$offset[-1], colour = "grey80", linewidth = 0.2))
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
# for the report builder (wgs_report/build_report.R): amp/homdel for every gene (e.g. the circRNA biogenesis genes)
# and the copy-number segments (copy number at each variant's locus)
GCN_ALL <- gene_cn(CN$seg, gene_coords)
wtab(GCN_ALL, "gene_copy_number_all")
wtab(CN$seg[, intersect(c("patient", "chrom", "start", "end", "log2r", "total", "minor", "state", "loh", "source"), names(CN$seg)), with = FALSE],
     "cn_segments")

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
hpv_box <- function(d, y, ylab, log = FALSE, width = 0.25) {
  # boxes half their old width (user, 2026-12-15) and a wider x expansion, which brings the two groups closer together
  p <- ggplot(d, aes(HPV, .data[[y]], colour = HPV)) + geom_boxplot(outlier.shape = NA, width = width) +
    geom_jitter(width = 0.08, height = 0, size = 2) + scale_colour_manual(values = HPV_COL, guide = "none") +
    scale_x_discrete(expand = expansion(add = 0.85)) +
    labs(x = NULL, y = ylab, subtitle = hpv_test(d, y)) + theme(plot.subtitle = element_text(size = 8))
  if (log) p <- p + scale_y_log10()
  p
}

# ================================================================= FIGURES
# 01-04 oncoprints, lollipops, TCGA comparison -----------------------------
try_fig("01_oncoplot", {
  suppressPackageStartupMessages(library(maftools))
  cnt <- cn_genes[, .(Gene = gene, Sample_name = patient, CN = fifelse(state == "amp", "Amp", "Del"))]
  cd <- pairs[, .(Tumor_Sample_Barcode = patient, HPV = as.character(HPV))]
  m <- read.maf(MAF[, !c("vaf", "vid")], clinicalData = cd, cnTable = if (nrow(cnt)) cnt else NULL, verbose = FALSE)
  cn_lab <- if (opt$cn == "cnvkit") "CNVkit" else "ASCAT/CNVkit"
  if (nzchar(opt$oncokb)) {   # driver events only (OncoKB)
    okm_all <- fread(file.path(opt$oncokb, "oncokb_mutations.tsv"), sep = "\t", quote = "")   # every annotated mutation (figure 02)
    okv <- if (file.exists(file.path(opt$oncokb, "oncokb_version.tsv"))) fread(file.path(opt$oncokb, "oncokb_version.tsv"), sep = "\t") else NULL
    OKB_VER <- if (!is.null(okv) && "oncokb_data_version" %in% okv$item)
      paste(okv[item == "oncokb_data_version", value], okv[item == "oncokb_data_date", value]) else "data version not recorded"
    okm <- okm_all[evidence != "" & gene %in% drivers$gene]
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
  # one type per mutation class, so a low-support cell keeps its class colour (paler, in a smaller box).
  # The maftools palette has no classes, so it keeps the single "Low support" mark.
  lowc[, type := if (opt$onco_palette == "maftools") "Low support" else paste0(cls, LOWSUP_SFX)]
  low_cn <- lowc[, .(Gene = gene, Sample_name = patient, CN = type)]
  vc <- maftools:::get_vcColors(websafe = FALSE); vc["Low support"] <- LOW_COL; vc["Low coverage"] <- NA_COL
  low_txt <- if (nrow(lowc)) sprintf("Light blue = low-support mutation (%d tumors: in the reads or one caller, not in the consensus; not counted in TMB)",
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
    # low coverage = low detection power and no alteration seen; drawn like a CN event (grey bar), but kept out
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
    s_order <- c(s_order, setdiff(pairs[order(HPV, patient), patient], s_order))   # maftools' waterfall order
    if (opt$onco_order != "waterfall") {
      if (!opt$onco_order %in% c("tmb", "hpv_tmb")) stop("onco_order= must be tmb, hpv_tmb or waterfall")
      so <- SUM[, .(patient, tmb_coding, HPV = as.character(pairs$HPV[match(patient, pairs$patient)]))]
      so <- if (opt$onco_order == "tmb") so[order(-tmb_coding, patient)] else so[order(HPV != "HPV-", -tmb_coding, patient)]
      s_order <- so$patient
    }
    cn_all <- rbind(cn_in, na_cells[, .(Gene = gene, Sample_name = patient, CN = rep("Low coverage", .N))], low_cn)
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
    # row order by detected alterations (maftools would otherwise count the grey "low coverage" bars)
    # (low-support cells count for the row order only, so e.g. TP53 is not pushed to the bottom; not for the %)
    genes <- pct[order(-(n_alt + n_low_support), -n_alt, match(gene, drivers$gene)), gene]
    # drawn with ComplexHeatmap (maftools' oncoplot cannot border single cells or put the HPV track above the
    # matrix). Same data, sample order (maftools' sort from the first pass), gene order, colours and percentages.
    # maftools keeps the copy-number table as rows of @data (Amp/Del/...); mutations only here
    mut_d <- plot_na@data[as.character(Hugo_Symbol) %in% genes &
                          !as.character(Variant_Classification) %in% c("Amp", "Del", "CNV", "Low support", "Low coverage") &
                          !grepl(LOWSUP_SFX, as.character(Variant_Classification), fixed = TRUE),
                          .(n = .N, vc = as.character(Variant_Classification[1])),
                          by = .(gene = as.character(Hugo_Symbol), patient = as.character(Tumor_Sample_Barcode))]
    mut_d[n > 1, vc := "Multi_Hit"]   # as maftools: more than one driver mutation of the gene in the tumor
    LOW_NAME <- if (opt$onco_palette %in% names(PAL01)) PAL01[[opt$onco_palette]]$low_name else "Light blue"
    if (!opt$onco_palette %in% c("maftools", names(PAL01))) stop("onco_palette= must be maftools, cbioportal or okabe")
    if (opt$onco_palette != "maftools") {   # mutation classes; several mutations -> the most severe class
      mut_d <- plot_na@data[as.character(Hugo_Symbol) %in% genes &
                            !as.character(Variant_Classification) %in% c("Amp", "Del", "CNV", "Low support", "Low coverage") &
                          !grepl(LOWSUP_SFX, as.character(Variant_Classification), fixed = TRUE),
                            .(vc = ONCO_SEV[min(match(onco_cls(as.character(Variant_Classification)), ONCO_SEV))]),
                            by = .(gene = as.character(Hugo_Symbol), patient = as.character(Tumor_Sample_Barcode))]
      vc <- c(PAL01[[opt$onco_palette]]$cols, `Low coverage` = NA_COL); ONCO_BG <- PAL01[[opt$onco_palette]]$bg
      for (cl in unique(lowc$cls)) {   # pale class colour for each low-support class present
        vc[paste0(cl, LOWSUP_SFX)] <- if (cl %in% names(vc)) pale(vc[[cl]]) else "#BFC4C9"
      }
      HPV_COL <- c(PAL01[[opt$onco_palette]]$hpv, unknown = "grey60")
      HPV01 <- list(indigo_sand = c("HPV+" = "#332288", "HPV-" = "#DDCC77"), greys = c("HPV+" = "#4D4D4D", "HPV-" = "#BDBDBD"),
                    purples = c("HPV+" = "#54278F", "HPV-" = "#CBC9E2"))
      if (nzchar(opt$onco_hpv)) {
        if (!opt$onco_hpv %in% names(HPV01)) stop("onco_hpv= must be one of ", paste(names(HPV01), collapse = ", "))
        HPV_COL <- c(HPV01[[opt$onco_hpv]], unknown = "grey60")
      }
    }
    ev_all <- rbind(mut_d[, .(gene, patient, type = vc)],
                    cn_in[Gene %in% genes, .(gene = as.character(Gene), patient = as.character(Sample_name), type = as.character(CN))],
                    lowc[gene %in% genes, .(gene, patient, type)],
                    na_cells[, .(gene, patient, type = "Low coverage")])
    ev_all <- unique(ev_all[patient %in% s_order])
    ob <- onco_pieces(ev_all, genes, s_order, vc)
    mats <- ob$mats; types <- ob$types; leg_graphics <- ob$leg_graphics; leg_order <- ob$leg_order
    tmb <- SUM$tmb_coding[match(s_order, SUM$patient)]
    hpv <- as.character(pairs$HPV[match(s_order, pairs$patient)])
    top_ann <- ComplexHeatmap::HeatmapAnnotation(
      `Coding TMB (/Mb)` = ComplexHeatmap::anno_barplot(tmb, border = FALSE, gp = grid::gpar(fill = "#535C68", col = NA),
                                                        axis_param = list(gp = grid::gpar(fontsize = 9)), height = grid::unit(3.2, "cm")),
      HPV = hpv, col = list(HPV = HPV_COL[intersect(names(HPV_COL), hpv)]),
      simple_anno_size = grid::unit(3.5, "mm"), gap = grid::unit(2.5, "mm"),
      annotation_name_side = "left", annotation_name_gp = grid::gpar(fontsize = 10), annotation_name_rot = 0,
      annotation_name_offset = grid::unit(c(9, 2), "mm"),
      annotation_legend_param = list(HPV = list(title = "HPV", title_gp = grid::gpar(fontsize = 11, fontface = "bold"),
                                                labels_gp = grid::gpar(fontsize = 10))))
    pct_v <- pct$pct_altered[match(genes, pct$gene)]; pct_v[is.na(pct_v)] <- 0
    left_ann <- ComplexHeatmap::rowAnnotation(
      `% altered\n(adequate coverage)` = ComplexHeatmap::anno_barplot(pct_v, border = FALSE, gp = grid::gpar(fill = "#535C68", col = NA),
                                                         axis_param = list(direction = "reverse", at = c(0, 50, 100), gp = grid::gpar(fontsize = 9)),
                                                         ylim = c(0, 100), width = grid::unit(3.2, "cm")),
      annotation_name_side = "bottom", annotation_name_gp = grid::gpar(fontsize = 10), annotation_name_rot = 0)
    right_ann <- ComplexHeatmap::rowAnnotation(
      `No. of samples` = ComplexHeatmap::anno_oncoprint_barplot(setdiff(types, "Low coverage"), border = FALSE,
                                                                axis_param = list(gp = grid::gpar(fontsize = 9))),
      show_annotation_name = TRUE, annotation_name_side = "bottom", annotation_name_gp = grid::gpar(fontsize = 10), annotation_name_rot = 0)
    ht01 <- ComplexHeatmap::oncoPrint(mats, alter_fun = cell_fun, col = cols01, row_order = genes, column_order = s_order,
      remove_empty_columns = FALSE, remove_empty_rows = FALSE, show_pct = FALSE,
      top_annotation = top_ann, left_annotation = left_ann, right_annotation = right_ann,
      row_names_side = "left", row_names_gp = grid::gpar(fontsize = 11, fontface = "italic"),
      show_column_names = TRUE, column_names_gp = grid::gpar(fontsize = 10),
      column_title = sprintf("Hatched box = low coverage (<%g%% of coding bases callable, no driver mutation found). Left bar = %% altered among tumors with adequate coverage. Tumors ordered by %s.",
              CALLABLE_MIN, c(tmb = "coding TMB", hpv_tmb = "HPV status, then coding TMB", waterfall = "HPV status, then alteration pattern")[[opt$onco_order]]),
      column_title_gp = grid::gpar(fontsize = 10, col = "grey25"),
      heatmap_legend_param = list(title = "Alteration", at = leg_order, labels = gsub("_", " ", leg_order),
                                  graphics = leg_graphics[leg_order], nrow = 3, by_row = FALSE,
                                  title_gp = grid::gpar(fontsize = 11, fontface = "bold"), labels_gp = grid::gpar(fontsize = 10)))
    tm <- attr(DET, "tumor_min"); nm <- attr(DET, "normal_min")
    # caption wording approved by the user (2026-12-11); rule changed to % callable 2026-12-15
    na_txt <- paste0("Low coverage (hatched): coverage of the gene's coding sequence in this tumor is too low to call a mutation ",
                     "reliably: fewer than ", CALLABLE_MIN, "% of its coding bases have >=", if (is.na(tm)) 10 else tm, "x in the tumor and >=",
                     if (is.na(nm)) 6 else nm, "x in the normal, and no driver mutation was found. ",
                     "Applies to mutations only: amplifications and deletions come from copy number and are shown wherever found. ",
                     "Low-coverage tumors are left out of the % altered.")
    # low-support rule = tp53_check.py lowsupport defaults (--min-t-alt 2; no depth minimum)
    low_cap <- if (!nrow(lowc)) "" else if (opt$onco_palette == "maftools")
      paste0(LOW_NAME, " = potential ", paste(unique(lowc$gene), collapse = "/"), " mutation with low support ",
             "(shown if >=2 mutant reads in the tumor and none in the normal, at a coding or splice site, ",
             "and not already a consensus call; no minimum depth; not counted in TMB)")
    else paste0("Small bordered box in a paler shade = potential ", paste(unique(lowc$gene), collapse = "/"),
                " mutation with low support, coloured by its mutation class",
                if ("Unclassified" %in% lowc$cls) " (\"Unclassified\" where the call has no annotated consequence)" else "",
                ": >=2 mutant reads in the tumor and none in the normal, at a coding or splice site, not already a ",
                "consensus call; no minimum depth; not counted in TMB or the % altered")
    cap01 <- c(strwrap(na_txt, width = 165), if (nzchar(low_cap)) strwrap(low_cap, width = 165))
    cap_lines <- length(cap01)
    open_fig("01_oncoplot_drivers", width = 13.5, height = 4.9 + 0.27 * length(genes))
    ComplexHeatmap::draw(ht01, column_title = title01, column_title_gp = grid::gpar(fontsize = 14, fontface = "bold"),
                         heatmap_legend_side = "bottom", annotation_legend_side = "bottom", merge_legend = TRUE,
                         padding = grid::unit(c(6 + 5.5 * cap_lines, 4, 6, 6), "mm"))
    # the right bar's name is not drawn by anno_oncoprint_barplot; label it under its axis
    ComplexHeatmap::decorate_annotation("No. of samples", grid::grid.text("No. of samples", y = grid::unit(-11, "mm"),
                                        gp = grid::gpar(fontsize = 10)))
    grid::upViewport(0)
    grid::grid.text(paste(cap01, collapse = "\n"), x = grid::unit(8, "mm"), y = grid::unit(4, "mm"), just = c("left", "bottom"),
                    gp = grid::gpar(fontsize = 10, col = "grey25", lineheight = 1.15))
    wtab(pct, "oncoplot_pct_altered_assessable")
  }
  close_fig(); msg("wrote 01_oncoplot_drivers.pdf")
  vc_b <- if (opt$onco_palette == "maftools") {
    v <- maftools:::get_vcColors(websafe = FALSE); v["Low coverage"] <- NA_COL; v
  } else c(PAL01[[opt$onco_palette]]$cols, `Low coverage` = NA_COL)
  # ---- 02 top oncogenic genes (OncoKB), on the driver list or not ---------------------------------------
  # Figure 01 keeps only the HNSCC driver list; this one ranks every gene with an OncoKB oncogenic / likely
  # oncogenic MUTATION, so the oncogenic events outside the list are visible. Copy-number events are left out
  # (they are in 01 and 12) and so are low-support calls (OncoKB never saw them).
  if (nzchar(opt$oncokb)) {
    TOP_N_OK <- 30
    oko <- okm_all[ONCOGENIC %in% c("Oncogenic", "Likely Oncogenic"),
                   .(gene = as.character(gene), patient = as.character(patient),
                     vc = as.character(Variant_Classification))]
    if (!nrow(oko)) msg("no OncoKB oncogenic mutations: skipping 02_oncoplot_top_oncogenic") else {
      rank_o <- oko[, .(n_tumors = uniqueN(patient), n_mut = .N), by = gene][order(-n_tumors, -n_mut, gene)]
      genes_o <- rank_o[seq_len(min(TOP_N_OK, .N)), gene]
      s_order_o <- SUM[order(-tmb_coding, patient), patient]
      mut_o <- oko[gene %in% genes_o, .(type = if (opt$onco_palette == "maftools") {
                       if (.N > 1) "Multi_Hit" else vc[1]
                     } else ONCO_SEV[min(match(onco_cls(vc), ONCO_SEV))]), by = .(gene, patient)]
      alt_o <- unique(mut_o[, .(gene, patient)])
      checked_o <- if (is.null(DET)) character() else intersect(genes_o, unique(DET$gene))
      na_o <- if (length(checked_o))
        DET[gene %in% checked_o & !assessable][!alt_o, on = c("gene", "patient")][
          patient %in% s_order_o, .(gene, patient, type = "Low coverage")]
      else data.table(gene = character(), patient = character(), type = character())
      ev_o <- unique(rbind(mut_o[, .(gene, patient, type)], na_o)[patient %in% s_order_o])
      pct_o <- merge(rank_o[gene %in% genes_o], data.table(gene = genes_o)[, `:=`(
        n_assess = vapply(gene, function(g) sum(!s_order_o %in% na_o[gene == g, patient]), 1L),
        n_low_cov = vapply(gene, function(g) na_o[gene == g, uniqueN(patient)], 1L),
        coverage_checked = gene %in% checked_o,
        on_driver_list = gene %in% drivers$gene)], by = "gene")
      pct_o[, pct_altered := 100 * n_tumors / pmax(n_assess, 1)]
      setorder(pct_o, -n_tumors, -n_mut, gene)
      wtab(pct_o, "top_oncogenic_genes")
      ob_o <- onco_pieces(ev_o, genes_o, s_order_o, vc_b)
      dl_o <- ifelse(genes_o %in% drivers$gene, "yes", "no")
      top_ann_o <- ComplexHeatmap::HeatmapAnnotation(
        `Coding TMB (/Mb)` = ComplexHeatmap::anno_barplot(SUM$tmb_coding[match(s_order_o, SUM$patient)], border = FALSE,
          gp = grid::gpar(fill = "#535C68", col = NA), axis_param = list(gp = grid::gpar(fontsize = 9)),
          height = grid::unit(3.2, "cm")),
        HPV = as.character(pairs$HPV[match(s_order_o, pairs$patient)]),
        col = list(HPV = HPV_COL[intersect(names(HPV_COL), as.character(pairs$HPV))]),
        simple_anno_size = grid::unit(3.5, "mm"), gap = grid::unit(2.5, "mm"),
        annotation_name_side = "left", annotation_name_gp = grid::gpar(fontsize = 10), annotation_name_rot = 0,
        annotation_name_offset = grid::unit(c(9, 2), "mm"),
        annotation_legend_param = list(HPV = list(title = "HPV", title_gp = grid::gpar(fontsize = 11, fontface = "bold"),
                                                  labels_gp = grid::gpar(fontsize = 10))))
      left_ann_o <- ComplexHeatmap::rowAnnotation(
        `% altered\n(adequate coverage)` = ComplexHeatmap::anno_barplot(pct_o$pct_altered[match(genes_o, pct_o$gene)],
          border = FALSE, gp = grid::gpar(fill = "#535C68", col = NA), ylim = c(0, 100),
          axis_param = list(direction = "reverse", at = c(0, 50, 100), gp = grid::gpar(fontsize = 9)),
          width = grid::unit(3.2, "cm")),
        `On HNSCC driver list` = dl_o, col = list(`On HNSCC driver list` = c(yes = "#535C68", no = "#D9D9D9")),
        simple_anno_size = grid::unit(3.5, "mm"), gap = grid::unit(2.5, "mm"),
        show_annotation_name = c(`% altered\n(adequate coverage)` = TRUE, `On HNSCC driver list` = FALSE),
        annotation_name_side = "bottom", annotation_name_gp = grid::gpar(fontsize = 10), annotation_name_rot = 0,
        annotation_legend_param = list(`On HNSCC driver list` = list(title = "On HNSCC driver list (figure 01)",
          title_gp = grid::gpar(fontsize = 11, fontface = "bold"), labels_gp = grid::gpar(fontsize = 10))))
      right_ann_o <- ComplexHeatmap::rowAnnotation(
        `No. of samples` = ComplexHeatmap::anno_oncoprint_barplot(setdiff(ob_o$types, "Low coverage"), border = FALSE,
                                                                  axis_param = list(gp = grid::gpar(fontsize = 9))),
        show_annotation_name = TRUE, annotation_name_side = "bottom", annotation_name_gp = grid::gpar(fontsize = 10),
        annotation_name_rot = 0)
      ht_o <- ComplexHeatmap::oncoPrint(ob_o$mats, alter_fun = cell_fun, col = cols01, row_order = genes_o,
        column_order = s_order_o, remove_empty_columns = FALSE, remove_empty_rows = FALSE, show_pct = FALSE,
        top_annotation = top_ann_o, left_annotation = left_ann_o, right_annotation = right_ann_o,
        row_names_side = "left", row_names_gp = grid::gpar(fontsize = 11, fontface = "italic"),
        show_column_names = TRUE, column_names_gp = grid::gpar(fontsize = 10),
        column_title = "Mutations OncoKB calls oncogenic or likely oncogenic, in any gene. Tumors ordered by coding TMB.",
        column_title_gp = grid::gpar(fontsize = 10, col = "grey25"),
        heatmap_legend_param = list(title = "Alteration", at = ob_o$leg_order, labels = gsub("_", " ", ob_o$leg_order),
                                    graphics = ob_o$leg_graphics[ob_o$leg_order], nrow = 3, by_row = FALSE,
                                    title_gp = grid::gpar(fontsize = 11, fontface = "bold"), labels_gp = grid::gpar(fontsize = 10)))
      unchecked_o <- setdiff(genes_o, checked_o)
      off_list <- pct_o[on_driver_list == FALSE, gene]
      cap_o <- paste0(
        "Genes ranked by the number of tumors with an OncoKB oncogenic or likely oncogenic mutation (OncoKB ",
        OKB_VER, "); ", nrow(pct_o), " of ", rank_o[, .N], " such genes shown. Only mutations are counted: ",
        "amplifications and deep deletions are in figures 01 and 13, and low-support calls are left out ",
        "(OncoKB never annotated them).\n",
        if (length(off_list)) paste0("Not on the HNSCC driver list of figure 01, so these are visible only here: ",
          paste(off_list, collapse = ", "), ".\n") else "",
        "Hatched box = low coverage: fewer than ", CALLABLE_MIN, "% of the gene's coding bases reach >=",
        if (is.null(DET)) 10 else {tm <- attr(DET, "tumor_min"); if (is.na(tm)) 10 else tm}, "x in the tumor and >=",
        if (is.null(DET)) 6 else {nm <- attr(DET, "normal_min"); if (is.na(nm)) 6 else nm},
        "x in the normal and no mutation was found. Low-coverage tumors are left out of the % altered.\n",
        if (length(unchecked_o)) paste0("Not coverage-checked (no coding-depth profile; drawn unhatched): ",
          paste(unchecked_o, collapse = ", "), ".") else "")
      cap_o <- unlist(lapply(strsplit(cap_o, "\n", fixed = TRUE)[[1]], strwrap, width = 165))
      open_fig("02_oncoplot_top_oncogenic", width = 13.5, height = 5.2 + 0.27 * length(genes_o) + 0.16 * length(cap_o))
      title_o <- if (length(genes_o) < rank_o[, .N]) sprintf("Top %d genes with an OncoKB oncogenic mutation", length(genes_o))
                 else "Every gene with an OncoKB oncogenic mutation"
      ComplexHeatmap::draw(ht_o, column_title = title_o,
                           column_title_gp = grid::gpar(fontsize = 14, fontface = "bold"),
                           heatmap_legend_side = "bottom", annotation_legend_side = "bottom", merge_legend = TRUE,
                           padding = grid::unit(c(6 + 5.5 * length(cap_o), 4, 6, 6), "mm"))
      ComplexHeatmap::decorate_annotation("No. of samples", grid::grid.text("No. of samples", y = grid::unit(-11, "mm"),
                                          gp = grid::gpar(fontsize = 10)))
      grid::upViewport(0)
      grid::grid.text(paste(cap_o, collapse = "\n"), x = grid::unit(8, "mm"), y = grid::unit(4, "mm"), just = c("left", "bottom"),
                      gp = grid::gpar(fontsize = 10, col = "grey25", lineheight = 1.15))
      close_fig(); msg("wrote 02_oncoplot_top_oncogenic")
    }
  }
  # ---- 02b top mutated genes by count -------------------------------------------------------------------
  # Same drawing as figure 01 (ComplexHeatmap, same palette, same hatching), but with no OncoKB driver filter:
  # the gene list is maftools' ranking of the unfiltered non-synonymous calls. Drawn here rather than with
  # maftools::oncoplot() so the low-coverage cells can be hatched the same way.
  TOP_N <- 25
  gs_b <- maftools::getGeneSummary(m)
  genes_b <- gs_b[seq_len(min(TOP_N, nrow(gs_b))), Hugo_Symbol]
  s_order_b <- SUM[order(-tmb_coding, patient), patient]
  mut_b <- m@data[as.character(Hugo_Symbol) %in% genes_b &
                  !as.character(Variant_Classification) %in% c("Amp", "Del", "CNV"),
                  .(type = if (opt$onco_palette == "maftools") {
                      if (.N > 1) "Multi_Hit" else as.character(Variant_Classification[1])
                    } else ONCO_SEV[min(match(onco_cls(as.character(Variant_Classification)), ONCO_SEV))]),
                  by = .(gene = as.character(Hugo_Symbol), patient = as.character(Tumor_Sample_Barcode))]
  cn_b <- cnt[Gene %in% genes_b, .(gene = as.character(Gene), patient = as.character(Sample_name),
                                   type = as.character(CN))]
  alt_b <- unique(rbind(mut_b[, .(gene, patient)], cn_b[, .(gene, patient)]))
  # Low coverage needs per-base tumor/normal depth over the gene's CDS, which coverage_qc only measures for the
  # genes in its target BED. Genes it has not profiled get no hatching and are named in the caption.
  checked_b <- if (is.null(DET)) character() else intersect(genes_b, unique(DET$gene))
  na_b <- if (length(checked_b))
    DET[gene %in% checked_b & !assessable][!alt_b, on = c("gene", "patient")][
      patient %in% s_order_b, .(gene, patient, type = "Low coverage")]
  else data.table(gene = character(), patient = character(), type = character())
  ev_b <- unique(rbind(mut_b[, .(gene, patient, type)], cn_b, na_b)[patient %in% s_order_b])
  # % altered among the tumors where the gene is adequately covered (all 30 for an unprofiled gene)
  pct_b <- data.table(gene = genes_b)[, `:=`(
    n_assess = vapply(gene, function(g) sum(!s_order_b %in% na_b[gene == g, patient]), 1L),
    n_alt = vapply(gene, function(g) alt_b[gene == g, uniqueN(patient)], 1L),
    n_low_cov = vapply(gene, function(g) na_b[gene == g, uniqueN(patient)], 1L),
    coverage_checked = gene %in% checked_b)]
  pct_b[, pct_altered := 100 * n_alt / pmax(n_assess, 1)]
  wtab(pct_b, "top_mutated_pct_altered")
  ob_b <- onco_pieces(ev_b, genes_b, s_order_b, vc_b)
  tmb_b <- SUM$tmb_coding[match(s_order_b, SUM$patient)]
  hpv_b <- as.character(pairs$HPV[match(s_order_b, pairs$patient)])
  top_ann_b <- ComplexHeatmap::HeatmapAnnotation(
    `Coding TMB (/Mb)` = ComplexHeatmap::anno_barplot(tmb_b, border = FALSE, gp = grid::gpar(fill = "#535C68", col = NA),
                                                      axis_param = list(gp = grid::gpar(fontsize = 9)), height = grid::unit(3.2, "cm")),
    HPV = hpv_b, col = list(HPV = HPV_COL[intersect(names(HPV_COL), hpv_b)]),
    simple_anno_size = grid::unit(3.5, "mm"), gap = grid::unit(2.5, "mm"),
    annotation_name_side = "left", annotation_name_gp = grid::gpar(fontsize = 10), annotation_name_rot = 0,
    annotation_name_offset = grid::unit(c(9, 2), "mm"),
    annotation_legend_param = list(HPV = list(title = "HPV", title_gp = grid::gpar(fontsize = 11, fontface = "bold"),
                                              labels_gp = grid::gpar(fontsize = 10))))
  left_ann_b <- ComplexHeatmap::rowAnnotation(
    `% altered\n(adequate coverage)` = ComplexHeatmap::anno_barplot(pct_b$pct_altered[match(genes_b, pct_b$gene)],
      border = FALSE, gp = grid::gpar(fill = "#535C68", col = NA),
      axis_param = list(direction = "reverse", at = c(0, 50, 100), gp = grid::gpar(fontsize = 9)),
      ylim = c(0, 100), width = grid::unit(3.2, "cm")),
    annotation_name_side = "bottom", annotation_name_gp = grid::gpar(fontsize = 10), annotation_name_rot = 0)
  right_ann_b <- ComplexHeatmap::rowAnnotation(
    `No. of samples` = ComplexHeatmap::anno_oncoprint_barplot(setdiff(ob_b$types, "Low coverage"), border = FALSE,
                                                              axis_param = list(gp = grid::gpar(fontsize = 9))),
    show_annotation_name = TRUE, annotation_name_side = "bottom", annotation_name_gp = grid::gpar(fontsize = 10),
    annotation_name_rot = 0)
  ht_b <- ComplexHeatmap::oncoPrint(ob_b$mats, alter_fun = cell_fun, col = cols01, row_order = genes_b,
    column_order = s_order_b, remove_empty_columns = FALSE, remove_empty_rows = FALSE, show_pct = FALSE,
    top_annotation = top_ann_b, left_annotation = left_ann_b, right_annotation = right_ann_b,
    row_names_side = "left", row_names_gp = grid::gpar(fontsize = 11, fontface = "italic"),
    show_column_names = TRUE, column_names_gp = grid::gpar(fontsize = 10),
    column_title = "Genes ranked by the number of non-synonymous consensus mutations. No driver filter: gene length drives the ranking. Tumors ordered by coding TMB.",
    column_title_gp = grid::gpar(fontsize = 10, col = "grey25"),
    heatmap_legend_param = list(title = "Alteration", at = ob_b$leg_order, labels = gsub("_", " ", ob_b$leg_order),
                                graphics = ob_b$leg_graphics[ob_b$leg_order], nrow = 3, by_row = FALSE,
                                title_gp = grid::gpar(fontsize = 11, fontface = "bold"), labels_gp = grid::gpar(fontsize = 10)))
  unchecked_b <- setdiff(genes_b, checked_b)
  worst_b <- pct_b[coverage_checked == TRUE & n_low_cov > 0][order(-n_low_cov)]
  cap_b <- paste0(
    "Every non-synonymous consensus mutation, with no OncoKB driver filter, so this is a frequency ranking and not a ",
    "list of drivers: long genes (TTN, MUC16, CSMD1, LRP2) rank high by length alone. Amplifications and deletions are ",
    "shown only for the driver genes, the only genes with copy-number calls here.\n",
    "Hatched box = low coverage: fewer than ", CALLABLE_MIN, "% of the gene's coding bases reach >=",
    if (is.null(DET)) 10 else {tm <- attr(DET, "tumor_min"); if (is.na(tm)) 10 else tm}, "x in the tumor and >=",
    if (is.null(DET)) 6 else {nm <- attr(DET, "normal_min"); if (is.na(nm)) 6 else nm},
    "x in the normal and no mutation was found, so a wild-type call there is unreliable. Low-coverage tumors are left out of the % altered.\n",
    if (nrow(worst_b)) paste0("Coverage checked in ", length(checked_b), " of ", length(genes_b), " genes: ",
      paste(sprintf("%s low in %d of %d tumors", worst_b$gene, worst_b$n_low_cov, length(s_order_b)), collapse = ", "),
      if (length(setdiff(checked_b, worst_b$gene))) paste0("; adequate in every tumor for ",
        paste(setdiff(checked_b, worst_b$gene), collapse = ", ")) else "", ".\n") else "",
    if (length(unchecked_b)) paste0("Not yet coverage-checked (no coding-depth profile; shown unhatched, so an undercovered ",
      "gene here looks unmutated rather than unassessed): ", paste(unchecked_b, collapse = ", "), ".") else "")
  cap_b <- unlist(lapply(strsplit(cap_b, "\n", fixed = TRUE)[[1]], strwrap, width = 165))
  open_fig("02b_oncoplot_top_mutated", width = 13.5, height = 5.2 + 0.27 * length(genes_b) + 0.16 * length(cap_b))
  ComplexHeatmap::draw(ht_b, column_title = sprintf("Top %d mutated genes by count (unfiltered)", length(genes_b)),
                       column_title_gp = grid::gpar(fontsize = 14, fontface = "bold"),
                       heatmap_legend_side = "bottom", annotation_legend_side = "bottom", merge_legend = TRUE,
                       padding = grid::unit(c(6 + 5.5 * length(cap_b), 4, 6, 6), "mm"))
  ComplexHeatmap::decorate_annotation("No. of samples", grid::grid.text("No. of samples", y = grid::unit(-11, "mm"),
                                      gp = grid::gpar(fontsize = 10)))
  grid::upViewport(0)
  grid::grid.text(paste(cap_b, collapse = "\n"), x = grid::unit(8, "mm"), y = grid::unit(4, "mm"), just = c("left", "bottom"),
                  gp = grid::gpar(fontsize = 10, col = "grey25", lineheight = 1.15))
  close_fig(); msg("wrote 02b_oncoplot_top_mutated")
  # lollipops for the tier-1/2 mutation drivers that are mutated here
  lg <- intersect(drivers[tier <= 2 & grepl("mut", alteration), gene], m@data[, unique(as.character(Hugo_Symbol))])
  if (length(lg)) {
    open_fig("03_lollipops", width = 10, height = 4)
    for (g in lg) {   # label the residues hit more than once
      pos <- m@data[Hugo_Symbol == g, .N, by = .(aa = as.numeric(gsub("\\D", "", sub("^p\\.[A-Za-z*]+([0-9]+).*", "\\1", HGVSp_Short))))][N > 1 & !is.na(aa), aa]
      r <- try(lollipopPlot(m, gene = g, AACol = "HGVSp_Short", showMutationRate = TRUE,
                            labelPos = if (length(pos)) pos else NULL), silent = TRUE)
      if (inherits(r, "try-error")) msg("lollipop", g, "failed:", conditionMessage(attr(r, "condition")))
    }
    close_fig(); msg("wrote 03_lollipops.pdf")
  }
  # ---- 04 circRNA biogenesis genes ---------------------------------------------------------------------
  # Same drawing as 02/02b for the curated circRNA biogenesis list: every gene is shown, altered or not, so the
  # figure answers "is the circRNA machinery itself mutated in these tumors?" rather than ranking genes.
  BIO <- if (nzchar(opt$biogenesis) && file.exists(opt$biogenesis)) fread(opt$biogenesis) else NULL
  if (!is.null(BIO) && nrow(BIO) && "gene" %in% names(BIO)) {
    genes_c0 <- unique(as.character(BIO$gene))
    grp_c <- setNames(as.character(BIO$group[match(genes_c0, BIO$gene)]), genes_c0)
    grp_c <- fcase(grepl("^production$|production;", grp_c), "production",
                   grepl("brake", grp_c), "production brake",
                   grepl("decay", grp_c), "decay", default = "export / m6A / splicing")
    names(grp_c) <- genes_c0
    mut_c <- m@data[as.character(Hugo_Symbol) %in% genes_c0 &
                    !as.character(Variant_Classification) %in% c("Amp", "Del", "CNV"),
                    .(type = if (opt$onco_palette == "maftools") {
                        if (.N > 1) "Multi_Hit" else as.character(Variant_Classification[1])
                      } else ONCO_SEV[min(match(onco_cls(as.character(Variant_Classification)), ONCO_SEV))]),
                    by = .(gene = as.character(Hugo_Symbol), patient = as.character(Tumor_Sample_Barcode))]
    cn_c <- if (exists("GCN_ALL") && nrow(GCN_ALL))
      GCN_ALL[gene %in% genes_c0 & state %in% c("amp", "homdel"),
              .(gene = as.character(gene), patient = as.character(patient),
                type = fifelse(state == "amp", "Amp", "Del"))]
    else data.table(gene = character(), patient = character(), type = character())
    alt_c <- unique(rbind(mut_c[, .(gene, patient)], cn_c[, .(gene, patient)]))
    s_order_c <- SUM[order(-tmb_coding, patient), patient]
    checked_c <- if (is.null(DET)) character() else intersect(genes_c0, unique(DET$gene))
    na_c <- if (length(checked_c))
      DET[gene %in% checked_c & !assessable][!alt_c, on = c("gene", "patient")][
        patient %in% s_order_c, .(gene, patient, type = "Low coverage")]
    else data.table(gene = character(), patient = character(), type = character())
    ev_c <- unique(rbind(mut_c[, .(gene, patient, type)], cn_c, na_c)[patient %in% s_order_c])
    pct_c <- data.table(gene = genes_c0, group = unname(grp_c[genes_c0]))[, `:=`(
      n_mut = vapply(gene, function(g) mut_c[gene == g, uniqueN(patient)], 1L),
      n_cn  = vapply(gene, function(g) cn_c[gene == g, uniqueN(patient)], 1L),
      n_alt = vapply(gene, function(g) alt_c[gene == g, uniqueN(patient)], 1L),
      n_assess = vapply(gene, function(g) sum(!s_order_c %in% na_c[gene == g, patient]), 1L),
      n_low_cov = vapply(gene, function(g) na_c[gene == g, uniqueN(patient)], 1L),
      coverage_checked = gene %in% checked_c)]
    pct_c[, pct_altered := 100 * n_alt / pmax(n_assess, 1)]
    setorder(pct_c, -n_alt, group, gene)
    wtab(pct_c, "circrna_biogenesis_alterations")
    genes_c <- pct_c$gene
    ob_c <- onco_pieces(ev_c, genes_c, s_order_c, vc_b)
    top_ann_c <- ComplexHeatmap::HeatmapAnnotation(
      `Coding TMB (/Mb)` = ComplexHeatmap::anno_barplot(SUM$tmb_coding[match(s_order_c, SUM$patient)], border = FALSE,
        gp = grid::gpar(fill = "#535C68", col = NA), axis_param = list(gp = grid::gpar(fontsize = 9)),
        height = grid::unit(3.2, "cm")),
      HPV = as.character(pairs$HPV[match(s_order_c, pairs$patient)]),
      col = list(HPV = HPV_COL[intersect(names(HPV_COL), as.character(pairs$HPV))]),
      simple_anno_size = grid::unit(3.5, "mm"), gap = grid::unit(2.5, "mm"),
      annotation_name_side = "left", annotation_name_gp = grid::gpar(fontsize = 10), annotation_name_rot = 0,
      annotation_name_offset = grid::unit(c(9, 2), "mm"),
      annotation_legend_param = list(HPV = list(title = "HPV", title_gp = grid::gpar(fontsize = 11, fontface = "bold"),
                                                labels_gp = grid::gpar(fontsize = 10))))
    GRP_COL <- c(production = "#4D4D4D", `production brake` = "#8C8C8C", decay = "#BFBFBF",
                 `export / m6A / splicing` = "#E8E8E8")
    left_ann_c <- ComplexHeatmap::rowAnnotation(
      `% altered` = ComplexHeatmap::anno_barplot(pct_c$pct_altered[match(genes_c, pct_c$gene)], border = FALSE,
        gp = grid::gpar(fill = "#535C68", col = NA), ylim = c(0, 100),
        axis_param = list(direction = "reverse", at = c(0, 50, 100), gp = grid::gpar(fontsize = 9)),
        width = grid::unit(3.2, "cm")),
      Role = unname(grp_c[genes_c]), col = list(Role = GRP_COL),
      simple_anno_size = grid::unit(3.5, "mm"), gap = grid::unit(2.5, "mm"),
      show_annotation_name = c(`% altered` = TRUE, Role = FALSE),
      annotation_name_side = "bottom", annotation_name_gp = grid::gpar(fontsize = 10), annotation_name_rot = 0,
      annotation_legend_param = list(Role = list(title = "Role in circRNA biogenesis",
        title_gp = grid::gpar(fontsize = 11, fontface = "bold"), labels_gp = grid::gpar(fontsize = 10))))
    right_ann_c <- ComplexHeatmap::rowAnnotation(
      `No. of samples` = ComplexHeatmap::anno_oncoprint_barplot(setdiff(ob_c$types, "Low coverage"), border = FALSE,
                                                                axis_param = list(gp = grid::gpar(fontsize = 9))),
      show_annotation_name = TRUE, annotation_name_side = "bottom", annotation_name_gp = grid::gpar(fontsize = 10),
      annotation_name_rot = 0)
    ht_c <- ComplexHeatmap::oncoPrint(ob_c$mats, alter_fun = cell_fun, col = cols01, row_order = genes_c,
      column_order = s_order_c, remove_empty_columns = FALSE, remove_empty_rows = FALSE, show_pct = FALSE,
      top_annotation = top_ann_c, left_annotation = left_ann_c, right_annotation = right_ann_c,
      row_names_side = "left", row_names_gp = grid::gpar(fontsize = 11, fontface = "italic"),
      show_column_names = TRUE, column_names_gp = grid::gpar(fontsize = 10),
      column_title = "Curated circRNA biogenesis genes, every gene shown whether altered or not. Tumors ordered by coding TMB.",
      column_title_gp = grid::gpar(fontsize = 10, col = "grey25"),
      heatmap_legend_param = list(title = "Alteration", at = ob_c$leg_order, labels = gsub("_", " ", ob_c$leg_order),
                                  graphics = ob_c$leg_graphics[ob_c$leg_order], nrow = 3, by_row = FALSE,
                                  title_gp = grid::gpar(fontsize = 11, fontface = "bold"), labels_gp = grid::gpar(fontsize = 10)))
    cap_c <- paste0(
      "The ", length(genes_c), " curated circRNA biogenesis genes (", basename(opt$biogenesis),
      "): every non-synonymous or splice-site consensus mutation, plus CNVkit amplifications and deep deletions. ",
      "No driver filter - OncoKB has no verdict for most of these genes - so an alteration here is a candidate to ",
      "follow up against circRNA expression, not a driver call.\n",
      pct_c[n_alt > 0, .N], " of ", length(genes_c), " genes are altered in at least one tumor; ",
      uniqueN(alt_c$patient), " of ", length(s_order_c), " tumors carry at least one.\n",
      if (length(checked_c)) paste0("Hatched box = low coverage (fewer than ", CALLABLE_MIN,
        "% of the gene's coding bases callable and no mutation found); checked in ",
        paste(checked_c, collapse = ", "), ".\n") else
        paste0("None of these genes has a coding-depth profile yet (coverage_qc covers the driver list), so no cell ",
               "is hatched: an undercovered gene here looks unmutated rather than unassessed.\n"))
    cap_c <- unlist(lapply(strsplit(cap_c, "\n", fixed = TRUE)[[1]], strwrap, width = 165))
    open_fig("04_oncoplot_circrna_biogenesis", width = 13.5, height = 5.2 + 0.27 * length(genes_c) + 0.16 * length(cap_c))
    ComplexHeatmap::draw(ht_c, column_title = "circRNA biogenesis genes",
                         column_title_gp = grid::gpar(fontsize = 14, fontface = "bold"),
                         heatmap_legend_side = "bottom", annotation_legend_side = "bottom", merge_legend = TRUE,
                         padding = grid::unit(c(6 + 5.5 * length(cap_c), 4, 6, 6), "mm"))
    ComplexHeatmap::decorate_annotation("No. of samples", grid::grid.text("No. of samples", y = grid::unit(-11, "mm"),
                                        gp = grid::gpar(fontsize = 10)))
    grid::upViewport(0)
    grid::grid.text(paste(cap_c, collapse = "\n"), x = grid::unit(8, "mm"), y = grid::unit(4, "mm"), just = c("left", "bottom"),
                    gp = grid::gpar(fontsize = 10, col = "grey25", lineheight = 1.15))
    close_fig(); msg("wrote 04_oncoplot_circrna_biogenesis")
  } else msg("no circRNA biogenesis gene list (biogenesis=): skipping 04")
  open_fig("05_tcga_compare", width = 12, height = 5)
  try(tcgaCompare(m, cohortName = "This cohort", capture_size = EXOME_MB, logscale = TRUE))
  close_fig()
  assign("MAFOBJ", m, envir = .GlobalEnv)
})

# 05 TMB per sample -------------------------------------------------------
try_fig("06_tmb", {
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
  save_pdf((p1 / strip + plot_layout(heights = c(10, 1))) | (p2 / p3), "06_tmb", w = 14, h = 7)
})
wtab(SUM, "per_patient_summary")

# 06-09 signatures: SBS96 profiles, exposures, tobacco marks ----------------
SIG <- NULL
try_fig("07_signatures", {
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
  open_fig("07_sbs96_profiles", width = 12, height = 5)
  print(plot_96_profile(by_group(mm), condensed = TRUE) + ggtitle("SBS96, pooled by HPV status"))
  for (j in split(seq_len(ncol(mm)), ceiling(seq_len(ncol(mm)) / 6)))
    print(plot_96_profile(mm[, j, drop = FALSE], condensed = TRUE))
  close_fig(); msg("wrote 07_sbs96_profiles.pdf")

  # Exposures. A strict refit over 30 genomes still assigns something to ~35 signatures, which makes an unreadable
  # legend, so a signature is named only if it reaches sig_label_min of the SNVs in some tumor, or is one of the
  # signatures of interest below and reaches 5%. The rest are pooled as "other"; every number stays in
  # tables/sbs_signature_contributions.tsv. (Cut-off raised from 5% to 15% on 2026-12-15.)
  contrib[, frac := mutations / sum(mutations), by = patient]
  ann <- c(SBS1 = "clock-like", SBS5 = "clock-like", SBS2 = "APOBEC", SBS13 = "APOBEC", SBS4 = "tobacco",
           SBS92 = "tobacco (smoking, bladder)", SBS18 = "ROS", SBS40 = "clock-like", SBS3 = "HR deficiency", SBS16 = "alcohol?")
  mx <- contrib[, .(mx = max(frac)), by = signature]
  keep <- union(mx[mx >= as.numeric(opt$sig_label_min), signature], mx[signature %in% names(ann) & mx >= 0.05, signature])
  msg("signatures: ", uniqueN(contrib$signature), " fitted, ", length(keep), " named in 08/09 (rest pooled as \"other\")")
  cc <- copy(contrib)[, signature := fifelse(signature %in% keep, signature, "other")][, .(mutations = sum(mutations), frac = sum(frac)), by = .(patient, HPV, signature)]
  cc[, patient := factor(patient, levels = PATIENT_ORDER)]
  cc[, label := fifelse(signature %in% names(ann), paste0(signature, " (", ann[signature], ")"), signature)]
  sig_cap <- paste("Each bar is one tumor; colours are COSMIC v3.2 single-base-substitution signatures fitted to its",
                   "mutation spectrum (strict refit: a signature is kept only if it improves the fit).",
                   sprintf("A signature is named here only if it reaches %.0f%% of the SNVs in some tumor (or is a signature of",
                           100 * as.numeric(opt$sig_label_min)),
                   "interest reaching 5%); all the rest are pooled as \"other\". Every signature and count is in",
                   "tables/sbs_signature_contributions.tsv.")
  pa <- ggplot(cc, aes(patient, mutations, fill = label)) + geom_col() + facet_grid(~HPV, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = "SNVs assigned", fill = NULL, title = "SBS signature exposures: number of SNVs (COSMIC v3.2 refit, strict)") +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 8), legend.position = "bottom",
          legend.text = element_text(size = 9), legend.key.size = unit(4, "mm")) +
    guides(fill = guide_legend(nrow = 3, byrow = TRUE))
  pb <- pa + aes(y = frac) + scale_y_continuous(labels = scales::percent) +
    labs(y = "fraction of SNVs assigned", title = "SBS signature exposures: fraction of SNVs (COSMIC v3.2 refit, strict)")
  save_pdf(pa, "08_sbs_exposures_counts", w = 13, h = 6.5, caption = sig_cap)
  save_pdf(pb, "09_sbs_exposures_fraction", w = 13, h = 6.5, caption = sig_cap)

  # DBS78 / ID83 profile figures dropped 2026-12-15 (user); dbs78_matrix.tsv and id83_matrix.tsv still written
  cc_aa <- colSums(dbs_mat[grepl("^CC_", rownames(dbs_mat)), , drop = FALSE])
  # MutationalPatterns names these rows "C_deletion_<run length>" (1..5, "6+"); the old "^1_C_deletion" pattern
  # matched nothing, so this indicator was 0 for every tumor (fixed 2026-12-15). ID3 = 1-bp C deletions in SHORT
  # homopolymer runs (1-3 Cs); long runs are replication slippage, not tobacco damage.
  id3_rows <- grepl("^C_deletion_[123]$", rownames(ind_mat))
  if (!any(id3_rows)) msg("WARNING: no C_deletion rows matched in the ID83 matrix (MutationalPatterns naming changed?)")
  id3 <- colSums(ind_mat[id3_rows, , drop = FALSE])
  # C>A transversions: the mutation class SBS4 is made of, counted directly from the SBS96 matrix instead of taken
  # from the signature refit. SBS4 itself is kept in the table but no longer plotted (2026-12-15, user).
  snv_ca <- colSums(mm[grepl("\\[C>A\\]", rownames(mm)), , drop = FALSE])
  tob <- data.table(patient = colnames(mm),
                    SBS4 = sapply(colnames(mm), function(p) contrib[patient == p & signature == "SBS4", sum(mutations)]),
                    snv_total = colSums(mm), snv_CtoA = snv_ca[colnames(mm)],
                    dbs_total = colSums(dbs_mat)[colnames(mm)], dbs_CC = cc_aa[colnames(mm)],
                    id_total = colSums(ind_mat)[colnames(mm)], id_1bpC_del_short = id3[colnames(mm)])
  tob <- merge(tob, pairs[, .(patient, HPV)], by = "patient")
  tob[, `:=`(SBS4_frac = SBS4 / snv_total, snv_CtoA_frac = snv_CtoA / pmax(snv_total, 1),
             dbs_CC_frac = dbs_CC / pmax(dbs_total, 1), id3_frac = id_1bpC_del_short / pmax(id_total, 1))]
  wtab(tob, "tobacco_indicators")
  tob_cap <- paste("Three marks of tobacco-associated DNA damage, each as a fraction of that mutation type, HPV+ vs HPV-.",
                   "None of them comes from the COSMIC signature refit, so none inherits its instability at this mutation burden.",
                   "\nC>A fraction: the substitution class that the tobacco signature SBS4 is almost entirely made of",
                   "(benzo[a]pyrene adducts on guanine mispair to T, read as C>A on the other strand). Counted straight from the",
                   "SBS96 matrix. Caveat: C>A is also the oxidative-damage/OxoG class, so library oxidation inflates it; the",
                   "read-orientation filter in the consensus calls removes the usual artifacts but is not a guarantee.",
                   "\nDBS at CC: double-base substitutions starting CC (CC>AA is the smoking-related DBS2 pattern).",
                   "\nID3-like: 1-bp C deletions in short homopolymer runs (1-3 C), the small-indel mark of smoking.",
                   "\nTumors with few mutations of a given type give noisy fractions; p values are Wilcoxon, uncorrected.",
                   "\nThe SBS4 refit exposure is still in tables/tobacco_indicators.tsv (SBS4, SBS4_frac); it is not plotted",
                   "because it is flat and easily traded against SBS5/SBS40 in low-burden genomes: here it came out higher in",
                   "the HPV+ tumors, the opposite of the DBS and indel marks.")
  save_pdf(hpv_box(tob, "snv_CtoA_frac", "C>A fraction of SNVs") + ggtitle("C>A transversions (tobacco SNVs)") |
           hpv_box(tob, "dbs_CC_frac", "CC>NN fraction of DBS") + ggtitle("DBS at CC (DBS2-like)") |
           hpv_box(tob, "id3_frac", "1-bp C deletions in 1-3 C runs / all indels") + ggtitle("ID3-like (tobacco indels)"),
           "10_tobacco_indicators", w = 13, h = 5.6, caption = tob_cap)
})

KAT <- NULL   # kataegis foci, filled by the rainfall figure and reused by the APOBEC figure
# 10 rainfall plots + kataegis -------------------------------------------
try_fig("11_rainfall", {
  s <- V[vtype == "SNP"]
  s[, cls := paste0(ref, ">", alt)]
  flip <- s$ref %in% c("A", "G")
  comp <- function(x) chartr("ACGT", "TGCA", x)
  s[flip, cls := paste0(comp(ref), ">", comp(alt))]
  setorder(s, patient, chrom, pos)
  s[, imd := c(NA, diff(pos)), by = .(patient, chrom)]
  s[, gx := genome_x(chrom, pos)]
  # Trinucleotide context of the C/G SNVs, oriented so the mutated base is a C, so every kataegis focus can be
  # tested for the APOBEC3 motif TpCpW (W = A or T). Done here, not from the signature refit.
  suppressPackageStartupMessages(library(BSgenome.Hsapiens.UCSC.hg38))
  s[, tcw := FALSE]
  cg_i <- which(s$ref %in% c("C", "G"))
  if (length(cg_i)) {
    w3 <- Biostrings::getSeq(BSgenome.Hsapiens.UCSC.hg38,
                             GenomicRanges::GRanges(s$chrom[cg_i], IRanges::IRanges(s$pos[cg_i] - 1, s$pos[cg_i] + 1)))
    w3[s$ref[cg_i] == "G"] <- Biostrings::reverseComplement(w3[s$ref[cg_i] == "G"])
    set(s, cg_i, "tcw", grepl("^TC[AT]$", as.character(w3)))
  }
  # kataegis: >= 6 consecutive SNVs with mean inter-mutation distance <= 1 kb (Alexandrov 2013)
  kat <- s[!is.na(imd), {
    r <- rle(imd <= 1000); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
    k <- which(r$values & r$lengths >= 5)
    idx <- function(j) max(1L, starts[j] - 1L):ends[j]   # the focus also contains the SNV before the first gap
    if (length(k)) .(start = pos[starts[k]] - imd[starts[k]], end = pos[ends[k]], n = r$lengths[k] + 1L,
                     frac_C = sapply(k, function(j) mean(substr(cls[idx(j)], 1, 1) == "C")),
                     frac_CtoT_CtoG = sapply(k, function(j) mean(cls[idx(j)] %in% c("C>T", "C>G"))),
                     frac_TCW = sapply(k, function(j) mean(tcw[idx(j)])))
    else .(start = integer(), end = integer(), n = integer(), frac_C = numeric(),
           frac_CtoT_CtoG = numeric(), frac_TCW = numeric())
  }, by = .(patient, chrom)]
  # APOBEC-type focus: almost all C>T/C>G and at least half of them in the TpCpW motif (Nik-Zainal 2012)
  kat[, apobec_type := frac_CtoT_CtoG >= 0.8 & frac_TCW >= 0.5]
  kat[, width_kb := round((end - start) / 1000, 2)]
  setcolorder(kat, c("patient", "chrom", "start", "end", "width_kb", "n", "frac_C", "frac_CtoT_CtoG",
                     "frac_TCW", "apobec_type"))
  wtab(kat, "kataegis_foci")
  msg("kataegis:", nrow(kat), "foci in", uniqueN(kat$patient), "tumors;", sum(kat$apobec_type), "APOBEC-type")
  assign("KAT", kat, envir = .GlobalEnv)
  # Rainfall plot: every SNV plotted at its genome position against the distance to the previous SNV on that
  # chromosome. Evenly spread mutations form a band; a cluster drops to the bottom. Used to spot kataegis
  # (localized C>T/C>G showers at TpCpW, an APOBEC footprint, often near SV breakpoints) and hypermutated regions.
  open_fig("11_rainfall", width = 13, height = 4)
  for (p in PATIENT_ORDER) {
    d <- s[patient == p & !is.na(imd)]
    if (!nrow(d)) next
    g <- ggplot(d, aes(gx, imd, colour = cls)) + geom_point(size = 0.4, alpha = 0.6) + chrom_axis() +
      scale_y_log10() + scale_colour_manual(values = SBS6_COL, name = NULL) +
      labs(x = NULL, y = "distance to previous SNV (bp)",
           title = sprintf("%s (%s): %d SNVs, %d kataegis foci (%d APOBEC-type)", p, pairs$HPV[pairs$patient == p],
                           nrow(d), nrow(kat[patient == p]), kat[patient == p, sum(apobec_type)]),
           subtitle = paste("Each dot is an SNV; low points sit close to the previous one. Kataegis = >=6 SNVs with a mean gap <=1 kb.",
                            "APOBEC-type = >=80% C>T/C>G with >=50% at TpCpW (tables/kataegis_foci.tsv).")) +
      theme(plot.subtitle = element_text(size = 8, colour = "grey30")) +
      guides(colour = guide_legend(override.aes = list(size = 2)))
    print(g)
  }
  close_fig(); msg("wrote 11_rainfall.pdf")
})

# 11 APOBEC vs HPV --------------------------------------------------------
try_fig("12_apobec", {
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
    labs(x = "APOBEC SNVs + 1", y = "all SNVs", title = "APOBEC load vs total") +
    theme(legend.position = "bottom", legend.box = "vertical", legend.margin = margin(0, 0, 0, 0))
  # kataegis foci from the rainfall figure: localized SNV showers are the clearest APOBEC footprint there is,
  # because a focus is called from mutation positions alone, with no signature fitting and no motif assumption
  kat_cap <- ""
  if (!is.null(KAT)) {
    kp <- merge(pairs[, .(patient, HPV)],
                KAT[, .(n_foci = .N, n_apobec_foci = sum(apobec_type)), by = patient], by = "patient", all.x = TRUE)
    kp[is.na(n_foci), `:=`(n_foci = 0L, n_apobec_foci = 0L)]
    apo <- merge(apo, kp[, .(patient, n_foci, n_apobec_foci)], by = "patient", all.x = TRUE)
    wtab(apo, "apobec")
    p4 <- hpv_box(kp, "n_apobec_foci", "APOBEC-type kataegis foci per tumor") +
      ggtitle("Kataegis (position-based)")
    kat_cap <- paste0("\nBottom right: kataegis foci per tumor (>=6 consecutive SNVs a median <=1 kb apart) that are APOBEC-type: ",
                      ">=80% C>T/C>G and >=50% of them in the TpCpW motif. A focus is found from mutation positions alone, so this ",
                      "panel assumes neither a signature fit nor a motif. ", nrow(KAT), " foci in ", uniqueN(KAT$patient),
                      " tumors, ", sum(KAT$apobec_type), " of them APOBEC-type; per-focus motif fractions are in tables/kataegis_foci.tsv.")
  } else p4 <- patchwork::plot_spacer()
  apo_cap <- paste("APOBEC3 cytidine deaminases mutate C in a TCW context (W = A or T), giving C>T and C>G. They are the main",
                   "mutation source in HPV-driven HNSCC, so these panels test whether the HPV+ tumors here carry that mark.",
                   "\nTop left: share of SNVs assigned to the APOBEC signatures SBS2 + SBS13 (from the COSMIC refit).",
                   "\nTop right: motif enrichment, independent of signature fitting (Roberts 2013): how much more often mutated Cs sit in TCW",
                   "than Cs in the surrounding +/-20 bp. Above the dashed line (2x, with Fisher q < 0.05) is the usual APOBEC-high cut-off.",
                   "\nBottom left: APOBEC SNVs against total SNVs, so a high share is not just a low mutation count. Starred tumors carry a",
                   "PIK3CA helical hotspot (E542K/E545K), itself a TCW mutation and the classic APOBEC-driven driver in HPV+ HNSCC.",
                   kat_cap)
  save_pdf((p1 | p2) / (p3 | p4), "12_apobec_vs_hpv", w = 12.5, h = 9.5, caption = apo_cap)
})

# 12 genome-wide CN heatmap + frequency -----------------------------------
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

try_fig("13_cn_heatmap", {
  o <- bin_cn(CN$seg, setdiff(CHROMS, "chrX"))
  o[, gx := genome_x(chrom, mid)]
  o <- merge(o, pairs[, .(patient, HPV)], by = "patient")
  ord <- SUM[order(HPV, -fga), patient]
  o[, lab := factor(label_pt(patient), levels = rev(label_pt(ord)))]
  LIM <- CN_LIM
  o[, val := pmax(pmin(log2r, LIM), -LIM)]
  AUT <- setdiff(CHROMS, "chrX")   # chrX is not binned for this figure, so it must not appear on the axis either
  h <- ggplot(o, aes(gx, lab, fill = val)) + geom_tile(width = 1e6, height = 1) + chrom_axis(AUT) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-LIM, LIM), name = CN_LEGEND) +
    facet_grid(HPV ~ ., scales = "free_y", space = "free_y") +
    labs(x = NULL, y = NULL, title = if (opt$cn == "cnvkit") "Copy number (1 Mb bins; CNVkit log2 ratio, not purity-corrected)" else "Copy number (1 Mb bins; ASCAT relative to ploidy, * = CNVkit log2)") +
    theme(axis.text.y = element_text(size = 9), axis.text.x = element_text(size = 11),
          axis.title = element_text(size = 12), plot.title = element_text(size = 13),
          strip.text = element_text(size = 11), legend.title = element_text(size = 11),
          legend.text = element_text(size = 10), panel.spacing = unit(2, "pt"))
  fr <- o[HPV != "unknown", .(gain = mean(state %in% c("gain", "amp")), loss = -mean(state %in% c("loss", "homdel"))),
          by = .(HPV, gx)]
  fr <- melt(fr, id.vars = c("HPV", "gx"))
  f <- ggplot(fr, aes(gx, value, fill = variable)) + geom_col(width = 1e6) + chrom_axis(AUT) +
    facet_grid(HPV ~ .) + scale_fill_manual(values = c(gain = "#B2182B", loss = "#2166AC"), name = NULL) +
    scale_y_continuous(labels = function(x) paste0(abs(x) * 100, "%")) + labs(x = NULL, y = "patients") +
    theme(axis.text = element_text(size = 11), axis.title = element_text(size = 12),
          strip.text = element_text(size = 11), legend.text = element_text(size = 10))
  save_pdf(h / f + plot_layout(heights = c(3, 1.4)), "13_cn_heatmap", w = 15, h = 11)
  wtab(fr, "cn_frequency_by_hpv")
})

# 13 clustered CN heatmap (TCGA HNSCC 2015, Fig. 1b style) -----------------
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
try_fig("14_cn_clustered", {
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
  mut <- function(g) {   # mutated / low support / wild type / low coverage (no mutation seen)
    x <- ifelse(pts %in% nonsyn[gene == g, patient], "mutated", "wild type")
    x[x == "wild type" & pts %in% low07[gene == g, patient]] <- "low support"
    x[x == "wild type" & low_cov(g)] <- "low coverage"
    x
  }
  cnv <- function(g, st) pts %in% cn_genes[gene == g & state == st, patient]
  mut_genes <- c("TP53", "PIK3CA", "HRAS", "CASP8")
  for (g in mut_genes) A[, (g) := mut(g)]
  A[, CDKN2A := fcase(mut("CDKN2A") == "mutated" & cnv("CDKN2A", "homdel"), "mutated + deep deletion",
                      mut("CDKN2A") == "mutated", "mutated", cnv("CDKN2A", "homdel"), "deep deletion",
                      mut("CDKN2A") == "low support", "low support", mut("CDKN2A") == "low coverage", "low coverage",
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
    c(mutated = "black", "wild type" = "grey90", "low coverage" = NA_COL)
  if (has_low) mcol <- c(mcol[1], "low support" = LOW_COL, mcol[-1])
  shown <- mut_genes[vapply(mut_genes, function(g) any(A[[g]] %in% c("mutated", "low support", "low coverage")), logical(1))]
  hidden <- setdiff(mut_genes, shown)
  hpv_p <- A[HPV != "unknown", if (uniqueN(HPV) > 1 && uniqueN(cn_cluster) > 1)
    sprintf("CN cluster vs HPV: Fisher p = %.2g", fisher.test(table(cn_cluster, HPV))$p.value) else ""]
  anns <- c(list("CN cluster" = A$cn_cluster, HPV = A$HPV), setNames(lapply(shown, function(g) A[[g]]), shown),
            list(CDKN2A = A$CDKN2A, CCND1 = A$CCND1,
                 "Coding TMB /Mb" = anno_barplot(A$tmb_coding, height = unit(1.4, "cm"), gp = gpar(fill = "grey40", col = NA),
                                                 axis_param = list(side = "right", gp = gpar(fontsize = 7)))))
  cols <- c(list("CN cluster" = cl_col, HPV = HPV_COL[unique(A$HPV)]), setNames(rep(list(mcol), length(shown)), shown),
            list(CDKN2A = c("mutated + deep deletion" = "#542788", mutated = "black", "deep deletion" = "#2166AC",
                            "low support" = LOW_COL, none = if (is.null(DET)) "grey92" else "grey90", "low coverage" = NA_COL)[
                              c("mutated + deep deletion", "mutated", "deep deletion", if (has_low) "low support", "none",
                                if (!is.null(DET)) "low coverage")],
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
                                            " mutation", if (!is.null(DET)) " and no tumor has low coverage", " (track not shown)") else "",
                 if (!is.null(DET)) sprintf("\nWhite = low coverage: <%g%% of coding bases callable (tumor >=10x, normal >=6x) and no mutation found", CALLABLE_MIN) else "",
                 if (has_low) "\nLight blue = low-support mutation (reads or one caller, not in the consensus)" else "")
  # cluster features underneath: wrapped lines with a colour key
  lines <- lapply(seq_len(nrow(desc)), function(i) strwrap(desc$text[i], 125))
  n_lines <- sum(lengths(lines)) + nrow(desc) + 1
  foot_in <- 0.4 + 0.16 * n_lines
  H <- 12 + foot_in
  open_fig("14_cn_heatmap_clustered", width = 9.5, height = H)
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
  close_fig(); msg("wrote 14_cn_heatmap_clustered (", K, "clusters;", hpv_p, ")")
})

# 14 FGA vs TMB -----------------------------------------------------------
try_fig("15_fga_tmb", {
  d <- SUM[!is.na(fga) & !is.na(tmb_genome)]
  rho <- d[HPV != "unknown", .(lab = sprintf("%s: rho = %.2f", HPV[1], suppressWarnings(cor(fga, tmb_genome, method = "spearman")))), by = HPV]
  p <- ggplot(d, aes(fga, tmb_genome, colour = HPV)) + geom_point(size = 2.5) +
    ggrepel::geom_text_repel(aes(label = label_pt(patient)), size = 2.5, show.legend = FALSE) +
    scale_y_log10() + scale_colour_manual(values = HPV_COL) +
    labs(x = "fraction of genome altered", y = "mutations / Mb (genome)",
         title = "Copy-number burden vs mutation burden", subtitle = paste(rho$lab, collapse = "   "))
  save_pdf(p, "15_fga_vs_tmb", w = 7.5, h = 6)
})

# 15 breakpoint frequency -------------------------------------------------
try_fig("16_breakpoints", {
  if (!nrow(SV)) stop("no SVs")
  bp <- unique(rbind(SV[, .(patient, chrom, pos, class)], SV[, .(patient, chrom = chrom2, pos = pos2, class)]))
  bp[, bin := floor(pos / 1e6)]
  fq <- unique(bp[, .(patient, chrom, bin)])
  fq <- merge(fq, pairs[, .(patient, HPV)], by = "patient")
  n_grp <- pairs[, .N, by = HPV]
  fq <- fq[, .(n = .N), by = .(HPV, chrom, bin)]
  fq <- merge(fq, n_grp, by = "HPV")
  fq[, `:=`(pct = n / N, gx = genome_x(chrom, bin * 1e6 + 5e5))]
  wtab(fq, "breakpoint_frequency_1mb")   # the genome-wide frequency panel was dropped 2026-12-15 (user); table kept
  sc <- merge(SV_COUNT, pairs[, .(patient, HPV)], by = "patient")
  sc[, patient := factor(patient, levels = SUM[order(HPV, n_sv), patient])]
  p2 <- ggplot(sc, aes(patient, N, fill = class)) + geom_col() + facet_grid(~HPV, scales = "free_x", space = "free_x") +
    scale_fill_brewer(palette = "Set2", name = NULL) +
    labs(x = NULL, y = "somatic SVs", title = "Somatic structural variants per tumor (Manta PASS)") +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 10), axis.text.y = element_text(size = 11),
          axis.title = element_text(size = 12), plot.title = element_text(size = 13),
          strip.text = element_text(size = 11), legend.text = element_text(size = 10))
  save_pdf(p2, "16_breakpoint_frequency", w = 13, h = 6,
           caption = "Breakpoint counts per 1 Mb bin are in tables/breakpoint_frequency_1mb.tsv.")
})

# 16 circos per patient ---------------------------------------------------
try_fig("17_circos", {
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
  open_fig("17_circos_all", width = 8, height = 8)
  for (p in PATIENT_ORDER) if (p %in% CN$seg$patient) try(draw(p))
  close_fig(); circos.clear(); msg("wrote 17_circos_all.pdf")
})

# 17-19 HPV+ vs HPV- comparison panel ---------------------------------------
try_fig("18_hpv_comparison", {
  d <- copy(SUM)
  if (!is.null(SIG)) {
    sg <- SIG$contrib[, .(apobec = sum(mutations[signature %in% c("SBS2", "SBS13")]) / sum(mutations),
                          tobacco = sum(mutations[signature %in% c("SBS4", "SBS92")]) / sum(mutations),
                          clock = sum(mutations[signature %in% c("SBS1", "SBS5", "SBS40")]) / sum(mutations)), by = patient]
    d <- merge(d, sg, by = "patient", all.x = TRUE)
  }
  ps <- list(hpv_box(d, "tmb_genome", "mutations / Mb", log = TRUE) + ggtitle("TMB"),
             hpv_box(d, "fga", "fraction genome altered") + ggtitle("CN burden (FGA)"),
             hpv_box(d[, n_sv := n_sv + 1], "n_sv", "somatic SVs + 1", log = TRUE) + ggtitle("SV burden"))
  # LOH and ploidy come from ASCAT only; with few plausible fits the panels are all zeros and mislead, so they are
  # drawn only when enough tumors fit (2026-12-15).
  n_fit <- PP[ascat_status == "fit", .N]
  if (n_fit >= 8) ps <- c(ps, list(hpv_box(d[patient %in% PP[ascat_status == "fit", patient]], "loh_frac", "fraction genome LOH (ASCAT)") + ggtitle("LOH"),
                                   hpv_box(d[patient %in% PP[ascat_status == "fit", patient]], "ploidy", "ploidy (ASCAT)") + ggtitle("Ploidy")))
  else msg("12: LOH and ploidy panels left out (only", n_fit, "tumors with a plausible ASCAT fit)")
  if ("apobec" %in% names(d)) ps <- c(ps, list(hpv_box(d, "apobec", "SBS2+SBS13 fraction") + ggtitle("APOBEC"),
                                               hpv_box(d, "tobacco", "SBS4+SBS92 fraction") + ggtitle("Tobacco"),
                                               hpv_box(d, "clock", "SBS1+SBS5+SBS40 fraction") + ggtitle("Clock-like")))
  cap12 <- paste("Genome-wide measures of each tumor compared between HPV+ and HPV- cases; each dot is one tumor, p is a",
                 "Wilcoxon rank-sum test (uncorrected, exploratory).",
                 "\nTMB: somatic SNV+MNV+indel per callable Mb. CN burden (FGA): fraction of the autosomal genome with a",
                 "copy-number change.",
                 "\nSV burden: Manta somatic structural variants (+1, log scale).",
                 if (n_fit >= 8) "LOH / Ploidy: from ASCAT, restricted to tumors with a plausible fit."
                 else sprintf("LOH and ploidy are not shown: only %d tumors had a plausible ASCAT fit.", n_fit),
                 "\nAPOBEC / Tobacco / Clock-like: share of SNVs assigned to those COSMIC signature groups.",
                 "HPV-driven tumors are expected to be APOBEC-high and to carry fewer copy-number changes than smoking-related ones.")
  save_pdf(wrap_plots(ps, ncol = 3), "18_hpv_pos_vs_neg_burden", w = 12, h = if (length(ps) > 6) 8.5 else 6.2, caption = cap12)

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
  save_pdf(pl, "19_hpv_pos_vs_neg_drivers", w = 10, h = 2.6 + 0.25 * length(ord),
           caption = paste("Percentage of tumors in each HPV group with any alteration in the gene, split by alteration type.",
                           "Unlike the main oncoprint this counts every non-synonymous mutation, not only OncoKB driver events,",
                           "and it does not adjust for low coverage, so poorly covered genes look less altered than they are."))
  if (exists("MAFOBJ")) {
    m <- MAFOBJ
    sp <- lapply(c("HPV+", "HPV-"), function(g) subsetMaf(m, tsb = pairs[HPV == g, patient], verbose = FALSE))
    if (all(sapply(sp, function(x) nrow(x@data) > 0))) {
      cmp <- mafCompare(sp[[1]], sp[[2]], m1Name = "HPV+", m2Name = "HPV-", minMut = 2)
      wtab(as.data.table(cmp$results), "hpv_maf_compare")   # the forest plot was dropped 2026-12-15 (user); numbers kept
      g <- intersect(drivers$gene, getGeneSummary(m)$Hugo_Symbol)[1:min(15, length(intersect(drivers$gene, getGeneSummary(m)$Hugo_Symbol)))]
      # same colours as the main oncoprint, mapped from maftools' own class names onto figure 01's classes
      # (passing the figure-01 palette straight through matches the names in the wrong order and, for example,
      #  paints missense in the truncating colour)
      pc <- PAL01[[opt$onco_palette]]$cols
      co_cols <- c(Missense_Mutation = pc[["Missense"]],
                   Nonsense_Mutation = pc[["Truncating"]], Frame_Shift_Del = pc[["Truncating"]],
                   Frame_Shift_Ins = pc[["Truncating"]], Translation_Start_Site = pc[["Truncating"]],
                   Nonstop_Mutation = pc[["Truncating"]],
                   Splice_Site = pc[["Splice"]], In_Frame_Del = pc[["In-frame"]], In_Frame_Ins = pc[["In-frame"]],
                   Amp = pc[["Amp"]], Del = pc[["Del"]], Multi_Hit = "#4D4D4D")
      open_fig("20_hpv_cooncoplot", width = 11, height = 7)
      try(coOncoplot(sp[[1]], sp[[2]], m1Name = "HPV+", m2Name = "HPV-", genes = g, removeNonMutated = FALSE,
                     colors = co_cols, geneNamefont = 0.9, legendFontSize = 1.2, titleFontSize = 1.3, gene_mar = 6))
      close_fig()
    }
  }
})

# 20 HPV read-based figures (placeholder until the HPV analysis exists) ------
hpv_placeholder <- function(name, title, expect) {
  p <- ggplot() + annotate("text", x = 0, y = 0.2, label = title, size = 6, fontface = "bold") +
    annotate("text", x = 0, y = -0.2, label = paste("PLACEHOLDER: HPV analysis not run yet.\nExpected input:", expect),
             size = 3.5, colour = "grey30") + xlim(-1, 1) + ylim(-1, 1) + theme_void()
  save_pdf(p, name, w = 10, h = 5)
}
HPVDIR <- if (nzchar(opt$hpv)) opt$hpv else NA
try_fig("21_hpv_integration_map", {
  f <- file.path(HPVDIR, "hpv_integrations.tsv")
  if (is.na(HPVDIR) || !file.exists(f)) {
    hpv_placeholder("21_hpv_integration_map", "HPV integration sites across the genome",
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
    hi[, hpv := hpv_short(hpv_type)]
    # top: where in the human genome. Per-point gene labels were dropped 2026-12-15 (user: unreadable at this density);
    # the nearest gene for every breakpoint is in tables/hpv_integrations_annotated.tsv.
    p1 <- ggplot(hi, aes(gx, factor(patient, levels = rev(PATIENT_ORDER)), size = support, colour = hpv, shape = sample)) +
      geom_point(alpha = 0.8, position = position_nudge(y = ifelse(hi$sample == "normal", -0.25, 0))) + chrom_axis() +
      scale_shape_manual(values = c(tumor = 16, normal = 4), name = NULL) +
      scale_colour_manual(values = HPV_TYPE_COL, name = NULL) +
      scale_size_continuous(name = "fragments", range = c(1, 6)) +
      labs(x = NULL, y = NULL, title = "HPV integration breakpoints across the human genome (x = also seen in the adjacent normal)") +
      theme(axis.text = element_text(size = 9), plot.title = element_text(size = 12))
    # bottom: where in the viral genome, one column per HPV type (their reference coordinates differ), with an ORF map
    vir <- function(t) {
      d <- hi[hpv == t]; orf <- HPV_ORF[hpv == t]
      if (!nrow(d) || !nrow(orf)) return(NULL)
      xl <- c(0, orf[, max(len)])
      h <- ggplot(d, aes(hpv_pos)) + geom_histogram(binwidth = 200, fill = HPV_TYPE_COL[[t]]) +
        scale_x_continuous(limits = xl, expand = c(0, 0)) +
        labs(x = NULL, y = "breakpoints", title = sprintf("%s (%d breakpoints, %d tumors)", t, nrow(d), uniqueN(d$patient))) +
        theme(plot.title = element_text(size = 12), axis.title = element_text(size = 11), axis.text = element_text(size = 10))
      m <- ggplot(orf) +
        geom_rect(aes(xmin = start, xmax = end, ymin = 0, ymax = 1, fill = cls), colour = "white", linewidth = 0.3) +
        geom_text(aes(x = (start + end) / 2, y = 0.5, label = gene), size = 3.1,
                  colour = ifelse(orf$cls %in% c("E6/E7 (oncogenes)", "E1/E2/E5 (early)"), "white", "grey20")) +
        scale_fill_manual(values = HPV_ORF_COL, guide = "none") +
        scale_x_continuous(limits = xl, expand = c(0, 0)) + scale_y_continuous(expand = c(0, 0)) +
        labs(x = sprintf("position in the %s genome (bp)", t)) +
        theme_void() + theme(axis.title.x = element_text(size = 11, margin = margin(t = 4)),
                             axis.text.x = element_text(size = 10), axis.ticks.x = element_line(colour = "grey50"),
                             axis.line.x = element_line(colour = "grey50"), legend.position = "none")
      h / m + plot_layout(heights = c(4, 1.5))
    }
    vs <- Filter(Negate(is.null), lapply(names(HPV_TYPE_COL), vir))
    p2 <- if (length(vs)) wrap_plots(vs, nrow = 1) else plot_spacer()
    cap13 <- paste("Top: each dot is an HPV-human junction called by VIRUSBreakend (>=5 supporting fragments, host MAPQ >=30);",
                   "dot size is the number of supporting fragments. One integration event usually leaves several junctions, so",
                   "nearby dots in one tumor are not separate integration sites. The nearest gene for each is in",
                   "tables/hpv_integrations_annotated.tsv.",
                   "\nBottom: the same junctions by position in the viral genome, over a map of the viral ORFs. Integration",
                   "typically breaks E1/E2, removing E2's repression of E6/E7 and driving their expression, while E6/E7",
                   "themselves stay intact. Coordinates follow the reference each call was made against:",
                   "HPV16 = NC_001526.4, which begins inside E1, so E6/E7 lie at the far right; HPV33 = NC_001528.1.",
                   "E4 (inside E2) is not drawn. ORF shading: dark purple = E6/E7 (oncogenes), light purple = E1/E2/E5 (other",
                   "early genes), grey = L1/L2 (capsid), pale grey = URR (the control region driving E6/E7).")
    save_pdf(p1 / p2 + plot_layout(heights = c(2, 1.5)), "21_hpv_integration_map", w = 15, h = 11, caption = cap13)
  }
})
# The HPV WGS-vs-clinical table (used by the report and the HPV module); the figure was dropped 2026-12-15 (user).
try_fig("hpv_tables", {
  f <- file.path(HPVDIR, "hpv_summary.tsv")
  if (!is.na(HPVDIR) && file.exists(f)) {
    hs <- fread(f); hs[, rpm := hpv_reads / total_reads * 1e6]
    hs <- merge(hs, pairs[, .(patient, HPV)], by = "patient", all.x = TRUE)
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
  }
})

# 21-22 clonal vs subclonal (last: both figures need ASCAT fits, which batch1_final does not have) ----
try_fig("22_clonality", {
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
  save_pdf(p1, "22_ccf_per_patient", w = 13, h = 2 + 1.6 * ceiling(nrow(ok) / 6))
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
    save_pdf(p2 / p3 + plot_layout(heights = c(1.4, 1)), "23_driver_clonality", w = 11, h = 9)
  }
  msg("clonality: tumour depth ~22x gives wide CCF intervals; treat subclonal calls as tentative")
})

# ---------------------------------------------------------------- tidy the PNG folder (user, 2026-12-15)
# Multi-page figures are kept as the one combined PDF; their per-page PNGs are either dropped (the PDF is the record)
# or moved into a subfolder so the main folder stays readable.
if ("png" %in% FORMATS && !nzchar(opt$only)) {
  pd <- file.path(OUT, "png")
  drop <- c(list.files(pd, "^03_lollipops_[0-9]+\\.png$", full.names = TRUE),
            list.files(pd, "^07_sbs96_profiles_(0[2-9]|[1-9][0-9])\\.png$", full.names = TRUE))  # keep _01, pooled by HPV
  if (length(drop)) { unlink(drop); msg("png: removed", length(drop), "per-page images (kept in the PDFs)") }
  for (st in list(c("11_rainfall", "rainfall_by_patient"), c("17_circos_all", "circos_by_patient"))) {
    f <- list.files(pd, paste0("^", st[1], "_[0-9]+\\.png$"), full.names = TRUE)
    if (length(f)) {
      dir.create(file.path(pd, st[2]), showWarnings = FALSE)
      file.rename(f, file.path(pd, st[2], basename(f)))
      msg("png: moved", length(f), "images to png/", st[2])
    }
  }
}

msg("done:", OUT)
