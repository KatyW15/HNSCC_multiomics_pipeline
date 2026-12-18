#!/usr/bin/env Rscript
# Final WGS report for one batch: a few main files that give an overview of every tumor, and supporting files with
# the detail for deeper analysis. Reads what the pipeline already made; computes nothing new except joins and
# per-patient summaries.
#
#   Rscript wgs_report/build_report.R results=<batch>/results figures=<wgs_figures out> inputs=<figure_inputs> \
#     clinical=master_samplesheet.csv out=report_<batch> [hpv=<hpv_results_table.R out>] [qc=<qc_summary.tsv>] \
#     [germline=<germline bundle>] [pipeline_info=<pipeline_info folder>] [batch=<name>]
#
# Inputs
#   results=        <batch>/results from collect_results.sh (tables/main, tables/supplemental, variants/)   [required]
#   figures=        output folder of wgs_figures.R (figures + tables/)                                       [required]
#   inputs=         figure_inputs bundle (pairs.tsv, csq_format.txt, snv/): the full VEP annotation per variant [required]
#   clinical=       master samplesheet (patient_id, hpv_status)                                               [required]
#   out=            output folder                                                                             [report]
#   hpv=            hpv_results_table.R output (hpv_results_by_patient.csv ...); else HPV columns come from
#                   results/tables/main/hpv_by_sample.tsv only
#   qc=             QC summary to use instead of results/tables/main/qc_by_sample.tsv (e.g. a re-graded one)
#   germline=       germline_extract bundle (or a germline_variants.tsv): fills S03 and the summary
#                   germline column. Build the table first with wgs_report/germline_table.R
#   pipeline_info=  sarek pipeline_info folder(s), ':'-separated: software versions for the methods
#   batch=          batch name for titles                                                  [folder name of results/..]
#
# Output (out/)
#   main/        wgs_summary.tsv (one row per patient), 01_oncoprint_drivers.pdf/png, 02_cn_heatmap_clustered.pdf/png
#   supplemental/tables/   S01-S27 tables (somatic variants, copy number, SVs, HPV, signatures, MSI/HRD, QC, TP53, ...)
#   supplemental/figures/  every other figure from wgs_figures.R
#   <batch>_WGS_report.xlsx   one workbook: README, data dictionary, wgs_summary, every S table except all somatic calls
#   data_dictionary.tsv       one row per table and per column of the main table
#   <batch>_WGS_report.md (+ .html when pandoc is available)   methods, key findings, limitations
#   README.md                  index of the files
# Study IDs are PHI: the report stays in private institutional storage, never in a repository or a public page.

suppressPackageStartupMessages(library(data.table))
options(warn = 1)
args <- commandArgs(trailingOnly = TRUE)
script_dir <- tryCatch(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))),
                       error = function(e) ".")
opt <- list(out = "report", hpv = "", qc = "", germline = "", pipeline_info = "", batch = "",
            drivers = file.path(script_dir, "../wgs_figures/hnscc_drivers.tsv"), biogenesis = "")
for (a in args) { kv <- regmatches(a, regexpr("=", a), invert = TRUE)[[1]]; opt[[kv[1]]] <- kv[2] }
for (k in c("results", "figures", "inputs", "clinical")) if (is.null(opt[[k]])) stop("missing ", k, "= (see the header)")
msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
CHROMS <- paste0("chr", c(1:22, "X"))
source(file.path(script_dir, "../wgs_figures/wgs_common.R"))   # SO_RANK, NONSYN, vep_to_maf_class, to_maf
if (!nzchar(opt$biogenesis)) {
  cand <- file.path(script_dir, c("../docs/circrna_biogenesis_genes.csv", "../circrna_biogenesis_genes.csv"))
  opt$biogenesis <- cand[file.exists(cand)][1]
}
RES <- normalizePath(opt$results); FIG <- normalizePath(opt$figures); IN <- normalizePath(opt$inputs)
FT <- file.path(FIG, "tables")
BATCH <- if (nzchar(opt$batch)) opt$batch else basename(dirname(RES))
OUT <- opt$out
for (d in c("main", "supplemental/tables", "supplemental/figures")) dir.create(file.path(OUT, d), recursive = TRUE, showWarnings = FALSE)
rd <- function(...) { f <- file.path(...); if (!file.exists(f)) stop("not found: ", f); fread(f, sep = "\t", quote = "", na.strings = c("", "NA")) }
rd_opt <- function(...) { f <- file.path(...); if (file.exists(f)) fread(f, sep = "\t", quote = "", na.strings = c("", "NA")) else NULL }
pid <- function(pair) sub("_tumor_wgs_vs_.*", "", pair)
# MSI: no validated WGS cutoff exists (WGS scores run far below exome scores; Anthony & Seoighe 2024).
# 10% is the conventional cutoff and is used only as a guard - batch-1 scores top out at 0.36%. A score anywhere
# near it, or far above the cohort range, needs the MMR-evidence check in report_spec.md before calling MSI-H.
MSI_PCT_THRESH <- 10

# ================================================================= inputs
pairs <- rd(IN, "pairs.tsv")
setnames(pairs, names(pairs), sub("^tumor_sample$", "tumor", sub("^normal_sample$", "normal", names(pairs))))
PAT <- sort(unique(pairs$patient))
drivers <- fread(opt$drivers, sep = "\t", fill = TRUE)   # some rows leave the last (notes) field empty
bio_tbl <- if (!is.na(opt$biogenesis) && file.exists(opt$biogenesis)) fread(opt$biogenesis) else NULL
biogen <- if (!is.null(bio_tbl)) bio_tbl$gene else character()
clin <- fread(opt$clinical)
clin <- unique(clin[, .(patient = as.character(patient_id), hpv_clinical = tolower(as.character(hpv_status)))])
clin[, hpv_clinical := fcase(hpv_clinical %in% c("positive", "pos", "+", "hpv+"), "HPV+",
                             hpv_clinical %in% c("negative", "neg", "-", "hpv-"), "HPV-", default = NA_character_)]
clin <- clin[patient %in% PAT][!duplicated(patient)]

pps   <- rd(FT, "per_patient_summary.tsv")
pur   <- rd(FT, "purity_ploidy.tsv")
cncl  <- rd(FT, "cn_clusters.tsv")
arms  <- rd(FT, "cn_arm_calls.tsv")
sigs  <- rd(FT, "sbs_signature_contributions.tsv")
gcn   <- rd(FT, "gene_copy_number_all.tsv")
seg   <- rd(FT, "cn_segments.tsv")
drv   <- rd(RES, "tables/main/oncokb_drivers_by_patient.tsv")
chord <- rd(RES, "tables/main/chord_hrd_by_patient.tsv")
msi   <- rd(RES, "tables/main/msi_by_pair.tsv")[, patient := pid(pair)]
qc    <- if (nzchar(opt$qc)) fread(opt$qc, sep = "\t", quote = "") else rd(RES, "tables/main/qc_by_sample.tsv")
cmb   <- rd(RES, "tables/supplemental/tmb_callable_mb_by_pair.tsv")
tn    <- rd(RES, "tables/main/tn_check_by_patient.tsv")
dev   <- rd(RES, "tables/supplemental/oncokb_driver_events.tsv")
okm   <- rd(RES, "tables/supplemental/oncokb_mutations.tsv")
calls <- fread(file.path(RES, "tables/supplemental/consensus_all_calls.tsv.gz"), sep = "\t", quote = "")
hpvp  <- if (nzchar(opt$hpv)) fread(file.path(opt$hpv, "hpv_results_by_patient.csv")) else NULL
germ  <- if (nzchar(opt$germline)) {   # germline_table.R output inside the germline_extract bundle
  gf <- if (dir.exists(opt$germline)) list.files(opt$germline, "^germline_variants\\.tsv$", full.names = TRUE,
                                                 recursive = TRUE) else opt$germline
  if (length(gf) == 1 && file.exists(gf)) rd(gf) else NULL
} else NULL
ovr   <- if (nzchar(opt$hpv) && file.exists(file.path(opt$hpv, "other_viruses_review.csv")))
           fread(file.path(opt$hpv, "other_viruses_review.csv")) else NULL   # S15
hpvs  <- rd(RES, "tables/main/hpv_by_sample.tsv")
msg("batch", BATCH, ":", length(PAT), "patients")

# ================================================================= somatic variants (consensus), full annotation
# Same reading order as read_snvs() in wgs_common.R, so the row id (vid) matches consensus_maf.tsv / OncoKB's vid
csq_fields <- readLines(file.path(IN, "csq_format.txt"))
keep_f <- c("Consequence", "IMPACT", "SYMBOL", "Gene", "Feature", "BIOTYPE", "CANONICAL", "MANE_SELECT", "EXON", "INTRON",
            "HGVSc", "HGVSp", "Protein_position", "Amino_acids", "Existing_variation", "gnomADe_AF", "gnomADg_AF",
            "MAX_AF", "CLIN_SIG")
keep_f <- intersect(keep_f, csq_fields)
out <- list()
for (i in seq_len(nrow(pairs))) {
  P <- pairs$pair[i]; f <- file.path(IN, "snv", paste0(P, ".tsv"))
  if (!file.exists(f) || file.size(f) == 0) next
  d <- fread(f, header = FALSE, sep = "\t", colClasses = "character", fill = TRUE)
  s <- names(d)[-(1:5)]
  nm <- sapply(s, function(cn) sub("=.*", "", d[[cn]][1]))
  tcol <- s[endsWith(nm, pairs$tumor[i])]; ncol <- s[endsWith(nm, pairs$normal[i])]
  tad <- tstrsplit(sub(".*=", "", d[[tcol]]), ",", fixed = TRUE); nad <- tstrsplit(sub(".*=", "", d[[ncol]]), ",", fixed = TRUE)
  out[[P]] <- data.table(pair = P, patient = pairs$patient[i], chrom = d$V1, pos = as.integer(d$V2), ref = d$V3,
                         alt = sub(",.*", "", d$V4), csq = d$V5,
                         t_ref = as.integer(tad[[1]]), t_alt = as.integer(tad[[2]]), n_ref = as.integer(nad[[1]]), n_alt = as.integer(nad[[2]]))
}
V <- rbindlist(out)[chrom %in% CHROMS]
V[, vid := .I]
e <- V[, .(entry = unlist(strsplit(csq, ",", fixed = TRUE))), by = vid]
parts <- tstrsplit(paste0(e$entry, "|END"), "|", fixed = TRUE, keep = match(keep_f, csq_fields))
e[, (keep_f) := parts]
e[, cons1 := vapply(strsplit(Consequence, "&", fixed = TRUE), function(t) t[which.min(match(t, SO_RANK, nomatch = 99))], "")]
e[, rank := match(cons1, SO_RANK, nomatch = 99)]
e[, `:=`(canon = CANONICAL %in% "YES", mane = !is.na(MANE_SELECT) & MANE_SELECT != "", pc = BIOTYPE %in% "protein_coding")]
setorder(e, vid, rank, -mane, -canon, -pc)
e <- e[!duplicated(vid)]
V <- merge(V, e[, c("vid", "cons1", keep_f), with = FALSE], by = "vid", all.x = TRUE)
V[, csq := NULL]
V[, variant_type := fcase(nchar(ref) == 1 & nchar(alt) == 1, "SNV", nchar(ref) == nchar(alt), "MNV",
                          nchar(alt) > nchar(ref), "INS", default = "DEL")]
vt <- fcase(V$variant_type == "SNV", "SNP", V$variant_type == "MNV", "ONP", V$variant_type == "INS", "INS", default = "DEL")
V[, Variant_Classification := vep_to_maf_class(cons1, vt, ref, alt)]
V[, `:=`(t_depth = t_ref + t_alt, vaf = round(t_alt / pmax(t_ref + t_alt, 1), 4),
         n_depth = n_ref + n_alt, n_vaf = round(n_alt / pmax(n_ref + n_alt, 1), 4))]
for (k in intersect(c("gnomADe_AF", "gnomADg_AF", "MAX_AF"), names(V))) set(V, j = k, value = suppressWarnings(as.numeric(V[[k]])))
# sanity check: vid lines up with the figures' MAF (same input, same order)
maf_ck <- rd(FT, "consensus_maf.tsv")[, .(vid, Tumor_Sample_Barcode, Chromosome, Variant_Type)]
ck <- merge(V[, .(vid, patient, chrom)], maf_ck, by = "vid")
if (nrow(ck) != nrow(V) || any(ck$patient != ck$Tumor_Sample_Barcode | ck$chrom != ck$Chromosome))
  stop("variant ids do not line up with consensus_maf.tsv: were figures= and inputs= made from the same bundle?")
# callers (consensus step) and OncoKB
cl <- calls[consensus == 1, .(pair, chrom, pos, ref, alt, callers)]
V <- merge(V, unique(cl, by = c("pair", "chrom", "pos", "ref", "alt")), by = c("pair", "chrom", "pos", "ref", "alt"), all.x = TRUE)
V[, n_callers := lengths(strsplit(gsub("_partial", "", callers), "+", fixed = TRUE))]
V[is.na(callers), n_callers := NA_integer_]
# every OncoKB field, so S01 is the one annotated variant table (S05 used to repeat it)
OKB_COLS <- c(ONCOGENIC = "oncokb_oncogenic", MUTATION_EFFECT = "oncokb_effect", HIGHEST_LEVEL = "oncokb_level",
              HIGHEST_DX_LEVEL = "oncokb_level_dx", HIGHEST_PX_LEVEL = "oncokb_level_px",
              ONCOKB_PROTEIN_CHANGE = "oncokb_protein_change", ONCOKB_CONSEQUENCE = "oncokb_consequence",
              GENE_IN_ONCOKB = "oncokb_gene_curated", VARIANT_IN_ONCOKB = "oncokb_variant_curated",
              evidence = "oncokb_driver_evidence", query_id = "oncokb_query_id")
okc <- intersect(names(OKB_COLS), names(okm))
V <- merge(V, unique(okm[, c("vid", okc), with = FALSE], by = "vid"), by = "vid", all.x = TRUE)
setnames(V, okc, unname(OKB_COLS[okc]))
V[, `:=`(driver_tier = drivers$tier[match(SYMBOL, drivers$gene)], circ_biogenesis_gene = SYMBOL %in% biogen)]
# copy number at the locus (CNVkit segment) and the gene's amp/homdel call
sg <- seg[, .(patient, chrom, start, end, cn_log2 = round(log2r, 3), cn_state = state)]; setkey(sg, patient, chrom, start, end)
vv <- V[, .(vid, patient, chrom, start = pos, end = pos)]; setkey(vv, patient, chrom, start, end)
ov <- foverlaps(vv, sg, nomatch = NA)[, .(vid, cn_log2, cn_state)][!duplicated(vid)]
V <- merge(V, ov, by = "vid", all.x = TRUE)
V <- merge(V, gcn[, .(patient, SYMBOL = gene, gene_cn_call = state)], by = c("patient", "SYMBOL"), all.x = TRUE)
setorder(V, patient, chrom, pos)
somatic_cols <- c("patient", "pair", "chrom", "pos", "ref", "alt", "variant_type", "SYMBOL", "Variant_Classification",
                  "cons1", "IMPACT", "Feature", "MANE_SELECT", "EXON", "HGVSc", "HGVSp", "Existing_variation",
                  "t_depth", "t_alt", "vaf", "n_depth", "n_alt", "n_vaf", "callers", "n_callers",
                  "gnomADe_AF", "gnomADg_AF", "MAX_AF", "CLIN_SIG", unname(OKB_COLS),
                  "driver_tier", "circ_biogenesis_gene", "cn_log2", "cn_state", "gene_cn_call")
somatic_cols <- intersect(somatic_cols, names(V))
SOM_ALL <- V[, ..somatic_cols]
setnames(SOM_ALL, c("SYMBOL", "cons1", "Feature", "Variant_Classification"), c("gene", "consequence", "transcript", "variant_class"))
SOM_COD <- SOM_ALL[variant_class %in% NONSYN]   # NONSYN (wgs_common.R) includes Splice_Site
msg(nrow(SOM_ALL), "somatic calls;", nrow(SOM_COD), "coding non-synonymous / splice")

# ================================================================= wgs_summary (one row per patient)
S <- data.table(patient = PAT)
S <- merge(S, pairs[, .(patient, tumor_id = tumor, normal_id = normal)], by = "patient", all.x = TRUE)
S <- merge(S, clin, by = "patient", all.x = TRUE)
# HPV
if (!is.null(hpvp)) {
  for (j in intersect(c("normal_notes", "other_virus_notes", "other_viruses"), names(hpvp)))
    set(hpvp, j = j, value = gsub("other_viruses_review.csv", "table S15", hpvp[[j]], fixed = TRUE))
  h <- hpvp[, .(patient = as.character(patient), hpv_wgs = wgs_hpv, hpv_wgs_category = wgs_hpv_category, hpv_concordant = agreement,
                hpv_type, hpv_copies_per_cell = tumor_copies_per_cell, hpv_integration = integration_status,
                hpv_integration_sites = top_integration_sites)]
  S <- merge(S, h, by = "patient", all.x = TRUE)
} else {
  h <- hpvs[sample == "tumor" | grepl("tumor", sample_id), .(patient, hpv_type, hpv_copies_per_cell = suppressWarnings(as.numeric(get(intersect(c("copies_per_cell", "hpv_copies_per_cell"), names(hpvs))[1]))))]
  S <- merge(S, h, by = "patient", all.x = TRUE)
}
# QC and depth
qt <- qc[type == "tumor"]; qn <- qc[type == "normal"]
S <- merge(S, qt[, .(patient, qc_tumor = overall, qc_tumor_reasons = reasons)], by = "patient", all.x = TRUE)
S <- merge(S, qn[, .(patient, qc_normal = overall, qc_normal_reasons = reasons)], by = "patient", all.x = TRUE)
S <- merge(S, cmb[, .(patient, tumor_mean_depth, normal_mean_depth)], by = "patient", all.x = TRUE)
S <- merge(S, qt[, .(patient, tumor_median_depth = MEDIAN_COVERAGE)], by = "patient", all.x = TRUE)
S <- merge(S, qn[, .(patient, normal_median_depth = MEDIAN_COVERAGE)], by = "patient", all.x = TRUE)
# burden, copy number
S <- merge(S, pps[, .(patient, n_snv, n_mnv, n_indel, n_sv, tmb_genome = round(tmb_genome, 3), tmb_coding = round(tmb_coding, 3),
                      fga = round(fga, 3))], by = "patient", all.x = TRUE)
S <- merge(S, pur[, .(patient, ascat_purity = fifelse(ascat_status == "fit", round(purity, 2), NA_real_),
                      ascat_ploidy = fifelse(ascat_status == "fit", round(ploidy, 2), NA_real_), ascat_status)], by = "patient", all.x = TRUE)
S <- merge(S, cncl[, .(patient, cn_cluster)], by = "patient", all.x = TRUE)
key_arms <- c("3p" = "loss", "3q" = "gain", "5p" = "gain", "8p" = "loss", "8q" = "gain", "9p" = "loss", "11q" = "gain", "18q" = "loss")
for (a in names(key_arms)) {
  col <- paste0("arm_", a, "_", key_arms[[a]])
  x <- arms[arm == a, .(patient, v = call %in% key_arms[[a]])]
  S[, (col) := x$v[match(patient, x$patient)]]
}
# MSI, HRD
S[, msi_score_pct := msi$msi_score_pct[match(patient, msi$patient)]]
S[, msi_status := fifelse(is.na(msi_score_pct), NA_character_, fifelse(msi_score_pct >= MSI_PCT_THRESH, "MSI-H", "MSS"))]
S <- merge(S, chord[, .(patient, hrd_status = hr_status, hrd_probability = p_hrd,
                        hrd_remark = fifelse(remarks_hr_status %in% c('""', ""), NA_character_, remarks_hr_status))], by = "patient", all.x = TRUE)
# drivers (OncoKB + coverage)
S <- merge(S, drv[, .(patient, n_oncogenic_drivers, n_driver_genes_low_coverage)], by = "patient", all.x = TRUE)
dw <- drv[, c("patient", intersect(drivers$gene, names(drv))), with = FALSE]
for (j in names(dw)[-1]) set(dw, j = j, value = as.character(dw[[j]]))
dl <- melt(dw, id.vars = "patient", variable.name = "gene", value.name = "v", variable.factor = FALSE)
dl <- dl[!is.na(v) & v != "" & !v %in% c("low coverage") & !grepl("low support", v)]
# driver_events: each driver-list event, mutations as the protein change (p.E545K), non-coding ones named
ev <- dev[on_driver_list %in% c(TRUE, "TRUE")]
ev[, label := fcase(event != "mut", paste(gene, event),
                    grepl("promoter", detail, ignore.case = TRUE), paste(gene, "promoter mutation (non-coding)"),
                    grepl("_splice$", detail), sprintf("%s splice-site mutation (%s)", gene, detail),
                    is.na(detail) | detail == "", paste(gene, "non-coding mutation"),
                    default = paste0(gene, " p.", detail))]
ev[, o := match(event, c("mut", "amp", "homdel"))]; setorder(ev, patient, o, gene)
S[, driver_events := vapply(patient, function(p) paste(ev[patient == p, label], collapse = "; "), "")]
# circRNA biogenesis genes (any non-synonymous/splice mutation, amp or homdel)
if (length(biogen)) {
  bc <- gcn[gene %in% biogen, .(patient, ev = paste(gene, state))]
  be <- rbind(SOM_COD[gene %in% biogen, .(patient, ev = paste(gene, "mut"))], bc)[, .(genes = paste(sort(unique(ev)), collapse = "; ")), by = patient]
  S[, circ_biogenesis_altered := patient %in% be$patient]
  S[, circ_biogenesis_events := be$genes[match(patient, be$patient)]]
}
S[, germline := if (is.null(germ)) { if (nzchar(opt$germline)) "candidates extracted; table not built" else "pending" }
                else vapply(patient, function(p) {
                  g <- germ[patient == p]
                  if (!nrow(g)) "none reported" else paste(sort(unique(g$gene)), collapse = "; ")
                }, "")]
setcolorder(S, c("patient", "tumor_id", "normal_id", "hpv_clinical"))
setorder(S, patient)

# ================================================================= supporting tables
# S04 is drv with the "mut" cells spelled out (protein change) and the low-coverage /
# low-support counts replaced by the gene names. drv itself is left alone: the figures use it.
t53ls <- rd_opt(RES, "tables/supplemental/tp53_low_support.tsv")
mlab <- dev[event == "mut", .(patient = as.character(patient), gene, detail)]
mlab[, lab := fcase(grepl("promoter", detail, ignore.case = TRUE), "promoter mutation (non-coding)",
                    grepl("_splice$", detail), sprintf("splice-site mutation (%s)", detail),
                    is.na(detail) | detail == "", "non-coding mutation",
                    default = paste0("p.", detail))]
mlab <- mlab[, .(lab = paste(unique(lab), collapse = ", ")), by = .(patient, gene)]
lslab <- if (!is.null(t53ls) && nrow(t53ls))
  t53ls[, .(lab = paste(unique(fifelse(!is.na(protein) & protein != "", protein, hgvsc)), collapse = ", ")),
        by = .(patient = as.character(patient), gene)] else mlab[0]
drv_s <- copy(drv)
gcols <- intersect(drivers$gene, names(drv_s))
for (g in gcols) {
  v <- as.character(drv_s[[g]])
  for (k in which(grepl("mut", v))) {
    p <- as.character(drv_s$patient[k])
    lb <- mlab[patient == p & gene == g, lab]
    if (!length(lb) && grepl("low support", v[k])) lb <- lslab[patient == p & gene == g, lab]
    if (length(lb)) set(drv_s, k, g, sub("mut", lb[1], v[k], fixed = TRUE))
  }
}
gmat <- as.matrix(drv_s[, ..gcols])
glist <- function(pat) apply(gmat, 1, function(r) {
  g <- gcols[!is.na(r) & grepl(pat, r)]
  if (length(g)) paste(g, collapse = ", ") else NA_character_
})
drv_s[, `:=`(genes_low_coverage = glist("low coverage"), genes_low_support = glist("low support"),
             n_driver_genes_low_coverage = NULL, n_driver_genes_low_support = NULL)]
setcolorder(drv_s, c("patient", "n_oncogenic_drivers", "n_oncogenic_events_all", "other_oncogenic_genes",
                     "genes_low_coverage", "genes_low_support"))

S_TABLES <- list()
add <- function(id, name, dt, desc) S_TABLES[[paste0(id, "_", name)]] <<- list(dt = dt, desc = desc)
add("S01", "somatic_variants_coding", SOM_COD, "Consensus somatic SNVs/indels that change a protein or hit a splice site: VEP, gnomAD, ClinVar, callers, copy number at the locus, and the full OncoKB annotation (oncogenicity, mutation effect, therapeutic/diagnostic/prognostic levels, whether the gene and the variant are curated, and the de-identified query id)")
add("S02", "somatic_variants_all", SOM_ALL, "Every consensus somatic SNV/MNV/indel (TSV only; too large for the workbook)")
add("S03", "germline_variants",
    if (!is.null(germ)) germ else data.table(status = "pending",
      note = "run wgs_report/germline_table.R on the germline_extract bundle, then pass germline=<bundle> here"),
    if (!is.null(germ))
      paste("Reportable germline variants (germline_table.R): a candidate in an ACMG SF, cancer-predisposition,",
            "HNSCC driver or circRNA biogenesis gene that ClinVar calls pathogenic/likely pathogenic (conflicting",
            "verdicts excluded), or that is predicted loss-of-function with population AF < 0.1%. common_in_gnomad",
            "and n_patients (how many of the cohort's unrelated patients carry it) flag common alleles and",
            "recurrent artifacts. IDENTIFYING DATA: private institutional storage; check IRB/consent before sharing")
    else "Germline variants (placeholder)")
add("S04", "driver_status_by_patient", drv_s, "Driver status per patient and gene: the protein change for mutations (non-coding ones named), amp/homdel for copy number, or low coverage / low support; genes_low_coverage and genes_low_support list which genes")
add("S05", "copy_number_driver_genes", merge(rd(FT, "driver_gene_copy_number.tsv"), rd(FT, "driver_detectability.tsv"), by = c("patient", "gene"), all = TRUE),
    "Driver genes: CNVkit amp/homdel call, plus % of coding bases callable (sets low coverage) and detection power (reference) per tumor")
add("S06", "copy_number_genes_all", gcn, "Every gene called amplified or homozygously deleted (CNVkit), per tumor")
add("S07", "copy_number_arms", arms, "Chromosome-arm gain/loss calls per tumor (fraction of the arm gained/lost)")
add("S08", "copy_number_segments", seg, "CNVkit segments per tumor (log2 ratio, state)")
add("S09", "copy_number_clusters", merge(rd(FT, "cn_clusters.tsv"), rd(FT, "cn_cluster_features.tsv"), by = "cn_cluster", all.x = TRUE),
    "Copy-number clusters (figure 14 heatmap) per tumor and what distinguishes each cluster")
add("S10", "structural_variants", rd(FT, "somatic_sv.tsv"), "Manta somatic structural variants (PASS) per tumor")
if (!is.null(hpvp)) add("S11", "hpv_by_patient", hpvp, "HPV per patient: WGS call, type, copies per cell, integration, agreement with clinical status, other viruses")
add("S12", "hpv_by_sample", hpvs, "VIRUSBreakend per CRAM (tumor and normal): HPV type, reads, copies per cell")
add("S13", "hpv_integrations", rd(FT, "hpv_integrations_annotated.tsv"), "HPV integration breakpoints with the host gene")
o_v <- rd_opt(RES, "tables/supplemental/hpv_all_viruses.tsv"); if (!is.null(o_v)) add("S14", "viruses_all", o_v, "Every virus VIRUSBreakend reported, per CRAM (contaminants and lentiviral vector sequence included)")
if (!is.null(ovr)) add("S15", "other_viruses_review", ovr,
    "Non-HPV viruses, one row per detection, with the evidence (reads, % of the genome covered, depth, mapping quality, integration junctions) and an assessment of each: a partial genome at high depth is a cloned fragment (lab vector or reagent contaminant), a whole genome thinly covered is viral DNA in the sample. The HIV-1 hit is lentiviral vector sequence, not a patient HIV result")
sig_w <- dcast(sigs, patient ~ signature, value.var = "mutations", fill = 0)
add("S16", "signatures_sbs", sig_w, "SBS signature refit (MutationalPatterns, strict refit to COSMIC v3.2): SNVs assigned to each signature per tumor, one column per signature; the numbers behind figures 06-08")
add("S17", "signature_indicators", merge(rd(FT, "tobacco_indicators.tsv"), rd(FT, "apobec.tsv"), by = c("patient", "HPV"), all = TRUE),
    "Fit-independent mutation-profile indicators per tumor, both classes: tobacco (C>A fraction, DBS CC>NN, 1-bp C deletions, plus the SBS4 refit exposure for comparison; figure 09) and APOBEC (TCW enrichment with Fisher p/q, SBS2+13 share, PIK3CA helical hotspot, kataegis foci and APOBEC-type foci; figures 10-11)")
msi[, msi_status := fifelse(is.na(msi_score_pct), NA_character_, fifelse(msi_score_pct >= MSI_PCT_THRESH, "MSI-H", "MSS"))]
add("S18", "msi", msi, sprintf("MSIsensor-pro per pair: sites, unstable sites, score and MSI status (MSI-H at >=%g%% unstable sites, else MSS)", MSI_PCT_THRESH))
add("S19", "hrd_chord", chord, "CHORD HR-deficiency probabilities, BRCA1/2 type, input counts")
add("S20", "qc_by_sample", qc, "QC grade, reasons and metrics per sample (grades are caveats; no sample was excluded)")
add("S21", "coverage_by_sample", rd(RES, "tables/main/coverage_by_sample.tsv"), "Depth, GC bias and driver-gene coverage per sample")
add("S22", "tn_check", tn, "Tumor/normal label check from allelic imbalance")
add("S23", "tp53_by_pair", rd(RES, "tables/main/tp53_by_pair.tsv"), "TP53 read-level check per pair, incl. tumor DNA in the normal")
add("S24", "tp53_low_support", rd(RES, "tables/supplemental/tp53_low_support.tsv"), "Low-support TP53 mutations (>=2 tumor reads, none in the normal; not consensus calls)")
add("S25", "tmb_callable_mb", cmb, "Callable genome per pair (TMB denominator) and mean depths")
add("S26", "driver_gene_list", drivers, "The HNSCC driver gene list behind figure 01 and the driver columns: gene, role (oncogene/TSG), which alteration types count, HPV group, pathway, tier and the published frequency. Tier 1-2 genes are the ones kept in figure 01 even with no alteration detected")
if (!is.null(bio_tbl)) add("S27", "circrna_biogenesis_gene_list", bio_tbl, "The curated circRNA biogenesis gene list behind figure 04 and the circ_biogenesis columns: gene, role in biogenesis, what is known to happen when it is lost, strength of the evidence and the citation")

for (k in names(S_TABLES)) {
  f <- file.path(OUT, "supplemental/tables", paste0(k, if (k == "S02_somatic_variants_all") ".tsv.gz" else ".tsv"))
  fwrite(S_TABLES[[k]]$dt, f, sep = "\t", na = "")
}
fwrite(S, file.path(OUT, "main/wgs_summary.tsv"), sep = "\t", na = "")

# ================================================================= figures
cpfig <- function(stem, dest) {
  for (ext in c("pdf")) { f <- file.path(FIG, paste0(stem, ".", ext)); if (file.exists(f)) file.copy(f, file.path(dest, paste0(stem, ".", ext)), overwrite = TRUE) }
  pngs <- list.files(file.path(FIG, "png"), paste0("^", stem, "(_[0-9]+)?\\.png$"), full.names = TRUE)
  if (length(pngs)) file.copy(pngs, dest, overwrite = TRUE)
}
main_figs <- c(`01_oncoprint_drivers` = "01_oncoplot_drivers", `02_cn_heatmap_clustered` = "14_cn_heatmap_clustered")
for (n in names(main_figs)) {
  for (f in c(list.files(FIG, paste0("^", main_figs[[n]], "\\.pdf$"), full.names = TRUE),
              list.files(file.path(FIG, "png"), paste0("^", main_figs[[n]], "(_[0-9]+)?\\.png$"), full.names = TRUE)))
    file.copy(f, file.path(OUT, "main", sub(main_figs[[n]], n, basename(f), fixed = TRUE)), overwrite = TRUE)
}
others <- setdiff(sub("\\.pdf$", "", list.files(FIG, "\\.pdf$")), main_figs)
for (st in others) cpfig(st, file.path(OUT, "supplemental/figures"))
# per-patient page images that wgs_figures.R puts in subfolders (rainfall, circos) travel with their folder;
# an empty source folder is not copied at all (2026-12-15)
for (sub in c("rainfall_by_patient", "circos_by_patient", "circos")) {
  src <- if (sub == "circos") file.path(FIG, "circos") else file.path(FIG, "png", sub)
  f <- if (dir.exists(src)) list.files(src, full.names = TRUE) else character()
  if (length(f)) {
    dir.create(file.path(OUT, "supplemental/figures", sub), showWarnings = FALSE, recursive = TRUE)
    invisible(file.copy(f, file.path(OUT, "supplemental/figures", sub), overwrite = TRUE))
  }
}

# ================================================================= data dictionary
coldesc <- c(
  patient = "Study patient ID", tumor_id = "Tumor sample name", normal_id = "Matched normal (adjacent tissue) sample name",
  hpv_clinical = "Clinical HPV status (master samplesheet)", hpv_wgs = "HPV status called from WGS (tumor copies per cell >= 1.5)",
  hpv_wgs_category = "WGS HPV tier: none / trace (<1.5 copies/cell, counted negative) / HPV+ (low, 1.5-5) / HPV+ (high, >=5)",
  hpv_concordant = "WGS vs clinical HPV agreement", hpv_type = "HPV genotype in the tumor", hpv_copies_per_cell = "Tumor HPV copies per cell",
  hpv_integration = "Integrated / episomal (HPV+ without integration breakpoints) / none",
  hpv_integration_sites = "Top integration sites (host gene or locus)",
  qc_tumor = "Tumor QC grade (pass/warn/fail; a caveat, never an exclusion)", qc_tumor_reasons = "Why the tumor was graded warn/fail",
  qc_normal = "Normal QC grade", qc_normal_reasons = "Why the normal was graded warn/fail", tumor_mean_depth = "Tumor mean depth (x)", normal_mean_depth = "Normal mean depth (x)",
  tumor_median_depth = "Tumor median depth (x); lower than the mean because of GC bias", normal_median_depth = "Normal median depth (x)",
  n_snv = "Consensus somatic SNVs", n_mnv = "Consensus somatic MNVs",
  n_indel = "Consensus somatic indels", n_sv = "Manta somatic SVs (PASS)", tmb_genome = "Somatic SNV+MNV+indel per callable Mb",
  tmb_coding = "Coding non-synonymous mutations per Mb (38 Mb exome; comparable to exome studies)", fga = "Fraction of the autosomal genome with a copy-number change (CNVkit)",
  ascat_purity = "ASCAT purity, only where ASCAT's fit passed the plausibility checks (else empty)", ascat_ploidy = "ASCAT ploidy, same rule",
  ascat_status = "ASCAT fit status: fit / implausible / no fit / failed", cn_cluster = "Copy-number cluster from the figure 14 heatmap (Ward clustering of 1 Mb CNVkit bins)",
  msi_score_pct = "MSIsensor-pro score (% unstable microsatellites); reported as continuous",
  msi_status = "MSS, or MSI-H at >=10% unstable sites. No validated WGS cutoff exists, so 10% is a guard only: batch-1 scores run 0.00-0.36% and a tumor near the cutoff needs the MMR-evidence check (report_spec.md)", hrd_status = "CHORD HR status (cannot_be_determined when <100 indels)",
  hrd_probability = "CHORD probability of HR deficiency", hrd_remark = "CHORD remark (e.g. <100 indels)",
  n_oncogenic_drivers = "Driver-list genes with an OncoKB oncogenic/likely oncogenic event", n_driver_genes_low_coverage = "Driver genes (mutation-type) with no driver mutation found and <50% of coding bases callable in this tumor (tumor >=10x and normal >=6x)",
  driver_events = "OncoKB oncogenic/likely oncogenic events in driver-list genes: mutations as the protein change (p.), non-coding ones named (splice site, promoter), copy-number as amp/homdel. Low-support TP53 calls are not included (see S04/S24)",
  circ_biogenesis_altered = "Any non-synonymous/splice mutation, amplification or homozygous deletion in a circRNA biogenesis gene (22-gene list)",
  circ_biogenesis_events = "Which circRNA biogenesis genes and how", germline = "Genes with a CANDIDATE germline variant in this patient (S03). Mostly unconfirmed: see S03's "
    "tumor_support, n_patients and common_in_gnomad flags before treating any of them as a finding")
for (a in grep("^arm_", names(S), value = TRUE)) coldesc[a] <- sprintf("Chromosome arm %s %s (>=50%% of the arm)", sub("arm_([^_]+)_.*", "\\1", a), sub(".*_", "", a))
dict <- rbind(
  data.table(file = "main/wgs_summary.tsv", column = names(S), description = unname(coldesc[names(S)])),
  data.table(file = "main/01_oncoprint_drivers", column = "", description = "Driver oncoprint (OncoKB drivers, CNVkit amp/homdel, low coverage hatched, low support light blue; tumors ordered by coding TMB)"),
  data.table(file = "supplemental/figures/", column = "", description = "02 top genes with an OncoKB oncogenic mutation (driver list or not), 02b top mutated genes (no driver filter), 03 lollipops, 04 circRNA biogenesis genes, 05 TCGA comparison, 06 TMB, 07 SBS96 profiles, 08/09 signature exposures (counts and fractions), 10 tobacco indicators, 11 rainfall, 12 APOBEC and kataegis, 13 CN heatmap and frequency, 15 FGA vs TMB, 16 SVs per tumor, 17 circos, 18/19/20 HPV comparisons, 21 HPV integration map"),
  data.table(file = "main/02_cn_heatmap_clustered", column = "", description = "Genome-wide CNVkit copy number, tumors clustered, with HPV, key mutation tracks and TMB"),
  rbindlist(lapply(names(S_TABLES), function(k) data.table(file = paste0("supplemental/tables/", k, if (k == "S02_somatic_variants_all") ".tsv.gz" else ".tsv"),
                                                          column = "", description = S_TABLES[[k]]$desc))))
dict[is.na(description), description := ""]
fwrite(dict, file.path(OUT, "data_dictionary.tsv"), sep = "\t")

# ================================================================= workbook
readme <- data.table(item = c("Batch", "Built", "Main", "Supporting", "Not in this workbook", "Privacy"),
                     value = c(BATCH, format(Sys.Date()), "wgs_summary (this workbook); figures in main/ (oncoprint, CN heatmap)",
                               "S-sheets; figures in supplemental/figures/", "S02 all somatic calls (main/supplemental TSV only: too large)",
                               "Study IDs and germline data are protected: private institutional storage only"))
sheets <- c(list(README = readme, data_dictionary = dict, wgs_summary = S),
            setNames(lapply(names(S_TABLES), function(k) S_TABLES[[k]]$dt), substr(names(S_TABLES), 1, 31)))
sheets[["S02_somatic_variants_all"]] <- NULL
sheets <- lapply(sheets, function(d) { d <- as.data.frame(d); for (j in seq_along(d)) if (is.character(d[[j]])) d[[j]] <- substr(d[[j]], 1, 32000); d })
writexl::write_xlsx(sheets, file.path(OUT, paste0(BATCH, "_WGS_report.xlsx")))
msg("wrote", file.path(OUT, paste0(BATCH, "_WGS_report.xlsx")), "(", length(sheets), "sheets )")

# ================================================================= report document
n <- nrow(S); pct <- function(x) sprintf("%d/%d (%d%%)", sum(x, na.rm = TRUE), n, round(100 * mean(x, na.rm = TRUE)))
med_rng <- function(x, d = 1) sprintf("%s (range %s-%s)", round(median(x, na.rm = TRUE), d), round(min(x, na.rm = TRUE), d), round(max(x, na.rm = TRUE), d))
top_drv <- dl[!grepl("low coverage|low support", v), .N, by = gene][order(-N)][1:min(8, .N)]
vers <- character()
for (p in strsplit(opt$pipeline_info, ":", fixed = TRUE)[[1]]) {
  f <- list.files(p, "software_mqc_versions.yml$", full.names = TRUE, recursive = TRUE)[1]
  if (!is.na(f)) vers <- c(vers, grep("^\\s{2,}[A-Za-z]", readLines(f), value = TRUE))
}
tool_v <- function(tool) { x <- grep(paste0("^\\s+", tool, ":"), vers, value = TRUE, ignore.case = TRUE)[1]; if (is.na(x)) "" else paste0(" ", gsub("[\"']", "", trimws(sub(".*:", "", x)))) }
qcfail <- S[qc_tumor == "fail", patient]
doc <- c(
  sprintf("# %s WGS report", BATCH), "",
  sprintf("Built %s by `wgs_report/build_report.R`. %d tumor/normal pairs. Main files: `main/wgs_summary.tsv`, `main/01_oncoprint_drivers`, `main/02_cn_heatmap_clustered`; supporting tables S01-S27 and figures in `supplemental/`; every table also in `%s_WGS_report.xlsx`; columns explained in `data_dictionary.tsv`.", format(Sys.Date()), n, BATCH), "",
  "## Methods (short)", "",
  sprintf("- **Alignment and calling:** nf-core/sarek 3.9.0 on GRCh38 (GATK bundle): BWA-MEM%s, GATK4 Mutect2%s, Strelka2%s, MuSE%s, Manta%s (minEdgeObservations 4), CNVkit%s, ASCAT, Control-FREEC; VEP%s annotation with HGVS.",
          tool_v("bwa"), tool_v("gatk4"), tool_v("strelka"), tool_v("muse"), tool_v("manta"), tool_v("cnvkit"), tool_v("ensemblvep")),
  "- **Somatic consensus:** SNVs called PASS by >= 2 of Mutect2, Strelka2 and MuSE; indels PASS in both Mutect2 and Strelka2. A Mutect2-filtered call is rescued by Strelka2 + MuSE unless filtered as panel_of_normals, germline or orientation (8-oxoG damage).",
  "- **TMB:** consensus SNV+MNV+indel per callable Mb (tumor >= 10x, normal >= 6x); coding TMB = non-synonymous per 38 Mb.",
  "- **Drivers:** OncoKB oncogenic/likely oncogenic mutations and CNVkit amplifications/deep deletions in an HNSCC driver list; a gene is marked *low coverage* in a tumor when fewer than 50% of its coding bases are callable (tumor >= 10x and normal >= 6x) and no driver mutation was found; genes altered only by amplification are not flagged. TP53 *low support* = >= 2 tumor reads, none in the normal, not a consensus call.",
  "- **Copy number:** CNVkit log2 ratios for every tumor (ASCAT fits were implausible for most tumors); arm calls and clusters from 1 Mb bins.",
  "- **Other:** MSIsensor-pro (paired), CHORD (HRD), VIRUSBreakend (HPV type, copies per cell, integration), MutationalPatterns (COSMIC SBS refit), somalier and Picard QC.", "",
  "## Key findings", "",
  sprintf("- **Cohort:** %d tumors; clinical HPV+ %d, HPV- %d. WGS HPV calls agree with clinical status in %s.", n, sum(S$hpv_clinical == "HPV+", na.rm = TRUE),
          sum(S$hpv_clinical == "HPV-", na.rm = TRUE), if ("hpv_concordant" %in% names(S)) pct(grepl("agree", S$hpv_concordant, ignore.case = TRUE)) else "n/a"),
  sprintf("- **Mutation burden:** coding TMB median %s mutations/Mb; genome TMB median %s per callable Mb.", med_rng(S$tmb_coding, 2), med_rng(S$tmb_genome, 2)),
  sprintf("- **Drivers:** median %s driver genes per tumor; %d tumors with none detected. Most frequent: %s.", med_rng(S$n_oncogenic_drivers, 1),
          sum(S$n_oncogenic_drivers == 0, na.rm = TRUE), paste(sprintf("%s (%d)", top_drv$gene, top_drv$N), collapse = ", ")),
  sprintf("- **TP53:** %d tumors with a confident TP53 driver mutation, %d with a low-support TP53 mutation; TP53 has low coverage in %d tumors.",
          sum(grepl("(^|;)mut($|;)", drv$TP53)), sum(grepl("low support", drv$TP53)), sum(drv$TP53 %in% "low coverage")),
  sprintf("- **Copy number:** fraction of genome altered median %s; %d copy-number clusters.", med_rng(S$fga, 2), uniqueN(na.omit(S$cn_cluster))),
  sprintf("- **MSI:** all %d tumors microsatellite stable (scores %s%%). **HRD:** %d HR-deficient, %d proficient, %d cannot be determined.", n,
          paste(range(S$msi_score_pct, na.rm = TRUE), collapse = "-"), sum(S$hrd_status == "HR_deficient", na.rm = TRUE),
          sum(S$hrd_status == "HR_proficient", na.rm = TRUE), sum(S$hrd_status == "cannot_be_determined", na.rm = TRUE)),
  if ("circ_biogenesis_altered" %in% names(S)) sprintf("- **circRNA biogenesis genes:** altered in %s tumors.", pct(S$circ_biogenesis_altered)) else NULL, "",
  "## Limitations", "",
  sprintf("- **Depth and GC bias:** tumor median depth %sx; GC-rich exons are poorly covered, so many driver genes have *low coverage* in many tumors (TP53 in %d). Absence of a mutation there is not evidence of wild type.",
          med_rng(S$tumor_median_depth, 0), sum(drv$TP53 %in% "low coverage")),
  "- **Normals are adjacent tissue:** some carry tumor DNA, which lowers sensitivity in those pairs (tp53_check tumor-in-normal estimate, S23).",
  "- **Copy number** is relative (CNVkit log2, not purity-corrected); purity/ploidy are reported only where ASCAT fit plausibly.",
  sprintf("- **QC:** no sample was excluded. %d tumors graded fail (%s); see S20.", length(qcfail), paste(qcfail, collapse = ", ")),
  if (is.null(germ))
    "- **Germline:** pending (table built after the germline extraction). Germline data are identifying; check IRB/consent terms before sharing."
  else sprintf(paste("- **Germline: a candidate list, not a result.** %d variants in %d of %d patients pass the panel + ClinVar/LoF filter",
                     "(S03), but only %d have a supporting read in the matched tumor, %d have none at >= 10x tumor coverage, and %d are",
                     "carried by >= 3 unrelated patients here. Rare and loss-of-function germline calls from these normals are mostly",
                     "false positives; confirm anything actionable with a targeted assay. Germline data are identifying; check",
                     "IRB/consent terms before sharing."),
               nrow(germ), uniqueN(germ$patient), n,
               if ("tumor_support" %in% names(germ)) sum(germ$tumor_support == "yes") else NA_integer_,
               if ("tumor_support" %in% names(germ)) sum(grepl("^no", germ$tumor_support)) else NA_integer_,
               if ("n_patients" %in% names(germ)) sum(germ$n_patients >= 3) else NA_integer_),
  "- **Privacy:** study IDs are protected; keep this report in private institutional storage.")
writeLines(doc, file.path(OUT, paste0(BATCH, "_WGS_report.md")))
# Word version of the write-up (md_to_docx.py needs only python3 - no pandoc, no extra packages)
md2docx <- file.path(script_dir, "md_to_docx.py")
docx_out <- file.path(OUT, paste0(BATCH, "_WGS_report.docx"))
if (file.exists(docx_out)) {
  # someone is editing the Word version by hand (the write-up is reviewed there); never overwrite it
  msg("NOTE:", basename(docx_out), "already exists and was left untouched; delete it to regenerate")
} else if (file.exists(md2docx) && nzchar(Sys.which("python3"))) {
  st <- system2("python3", c("-I", shQuote(md2docx), shQuote(file.path(OUT, paste0(BATCH, "_WGS_report.md"))),
                             shQuote(docx_out)), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(st, "status")) && attr(st, "status") != 0) msg("WARNING: .docx conversion failed:", paste(st, collapse = " "))
}
if (requireNamespace("rmarkdown", quietly = TRUE) && rmarkdown::pandoc_available()) {
  try(rmarkdown::pandoc_convert(paste0(BATCH, "_WGS_report.md"), to = "html", output = paste0(BATCH, "_WGS_report.html"),
                                options = c("--standalone", "--metadata", paste0("title=", BATCH, " WGS report")),
                                wd = normalizePath(OUT)), silent = TRUE)
}
idx <- c(sprintf("# %s WGS report: files", BATCH), "",
         "| File | What it is |", "|---|---|",
         sprintf("| `%s` | %s |", dict[column == "" | file == "main/wgs_summary.tsv", unique(file)],
                 vapply(dict[column == "" | file == "main/wgs_summary.tsv", unique(file)], function(f) if (f == "main/wgs_summary.tsv") "One row per patient: the overview of every tumor (columns in data_dictionary.tsv)" else dict[file == f, description][1], "")),
         sprintf("| `%s_WGS_report.xlsx` | All tables in one workbook (except S02) |", BATCH),
         sprintf("| `%s_WGS_report.md` | Methods, key findings, limitations |", BATCH),
         sprintf("| `%s_WGS_report.docx` | The same write-up as a Word document |", BATCH),
         "| `supplemental/figures/` | Every other figure (TMB, signatures, copy number, SVs, HPV). Multi-page figures are one PDF; per-patient images are in `rainfall_by_patient/` and `circos_by_patient/` |")
writeLines(idx, file.path(OUT, "README.md"))
msg("done:", OUT)
