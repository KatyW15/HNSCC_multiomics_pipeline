#!/usr/bin/env Rscript
# OncoKB step 3 of 3: map the OncoKB answers back to patients and call driver events.
#
#   Rscript oncokb_post.R dir=<oncokb dir>     (the out= of oncokb_prep.R; reads query/, private/, annotated/)
#
# Arguments (key=value):
#   dir=       oncokb folder made by oncokb_prep.R + oncokb_run.py                                           [required]
#   drivers=   HNSCC driver list (gene, role, tier)                     [../wgs_figures/hnscc_drivers.tsv]
#   coverage=  coverage_qc output (folder or cds_pair_gene.tsv); optional. A driver column with no event becomes
#              "low coverage" where < callable_min % of the gene's coding bases are callable in that tumor
#              (tumor >= 10x, normal >= 6x; genes whose
#              driver-list alteration includes "mut"; amplification-only genes are never masked), and
#              n_driver_genes_low_coverage is added
#   callable_min= % of coding bases that must be callable                                                 [50]
#   lowsupport= low-support mutations (tp53_check: folder or <batch>_tp53_low_support.tsv); optional. A driver cell
#              with no confirmed mutation shows "mut (low support)" (kept with any amp/homdel in the cell, and it
#              replaces "low coverage"); n_driver_genes_low_support is added. Never counted in n_oncogenic_drivers.
#   common=    shared readers                                                [../wgs_figures/wgs_common.R]
#
# Driver event rule (report_spec.md):
#   * OncoKB ONCOGENIC = Oncogenic or Likely Oncogenic (mutations, amplifications, deep deletions), or
#   * fallback: a truncating mutation (nonsense, frameshift, splice site) in a TSG from the driver list that OncoKB
#     has no verdict on (Unknown/Inconclusive). An explicit "Likely Neutral" is never overridden.
#   The gene of a mutation event is OncoKB's gene (Genome Nexus) when it gives one, else VEP's: the two disagree
#   where genes overlap (e.g. VEP LPAR6, OncoKB RB1 for a variant inside both).
#
# Outputs (in dir/):
#   oncokb_mutations.tsv     every queried mutation: patient, coordinates, VEP gene/class/protein change, OncoKB gene,
#                            protein change, ONCOGENIC, MUTATION_EFFECT, HIGHEST_LEVEL, VAF ...
#   oncokb_cna.tsv           every queried amp/homdel: patient, gene, state, cn_source, ONCOGENIC, HIGHEST_LEVEL ...
#   driver_events.tsv        one row per driver event: patient, gene, event (mut/amp/homdel), detail, evidence
#   drivers_per_patient.tsv  one row per patient: n_oncogenic_drivers (genes on the driver list with an event),
#                            n_oncogenic_events_all (any gene), other_oncogenic_genes, then one column per
#                            driver-list gene with mut / amp / homdel / combinations, empty if none
#   oncokb_version.tsv       OncoKB data version and settings used

suppressPackageStartupMessages(library(data.table))
options(warn = 1)
args <- commandArgs(trailingOnly = TRUE)
script_dir <- tryCatch(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))),
                       error = function(e) ".")
opt <- list(drivers = file.path(script_dir, "..", "wgs_figures", "hnscc_drivers.tsv"), coverage = "", callable_min = "50", lowsupport = "",
            common = file.path(script_dir, "..", "wgs_figures", "wgs_common.R"))
for (a in args) { kv <- regmatches(a, regexpr("=", a), invert = TRUE)[[1]]; opt[[kv[1]]] <- kv[2] }
if (is.null(opt$dir)) stop("usage: Rscript oncokb_post.R dir=<oncokb dir>")
D <- opt$dir
msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
rd <- function(...) fread(file.path(D, ...), sep = "\t", quote = "", colClasses = "character", na.strings = NULL)

ONC <- c("Oncogenic", "Likely Oncogenic")
TRUNC <- c("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site")
OKB_COLS <- c("ONCOGENIC", "MUTATION_EFFECT", "HIGHEST_LEVEL", "HIGHEST_DX_LEVEL", "HIGHEST_PX_LEVEL",
              "GENE_IN_ONCOKB", "VARIANT_IN_ONCOKB")

ids <- rd("private", "id_map.tsv")
drivers <- fread(opt$drivers, fill = TRUE)
drivers[, tier := as.integer(tier)]
setorder(drivers, tier)

# ---------------------------------------------------------------- mutations
keys <- rd("private", "mutation_keys.tsv")
am <- rd("annotated", "mutations.oncokb.maf")
if (!all(c("query_id", OKB_COLS, "ONCOKB_HUGO_SYMBOL", "ONCOKB_PROTEIN_CHANGE") %in% names(am)))
  stop("annotated/mutations.oncokb.maf lacks expected OncoKB columns")
if (nrow(am) != nrow(keys) || !setequal(am$query_id, keys$query_id)) stop("annotated mutations do not match the query (rerun step 2)")
# sample check: the S-number in the answer must be the one the key expects
chk <- merge(am[, .(query_id, s = Tumor_Sample_Barcode)], keys[, .(query_id, patient)], by = "query_id")
chk[, expect := ids$query_sample[match(patient, ids$patient)]]
if (any(chk$s != chk$expect)) stop("sample IDs in the annotated file do not match id_map.tsv")
M <- merge(keys, am[, c("query_id", "ONCOKB_HUGO_SYMBOL", "ONCOKB_PROTEIN_CHANGE", "ONCOKB_CONSEQUENCE", OKB_COLS), with = FALSE],
           by = "query_id")
M[, gene := fifelse(ONCOKB_HUGO_SYMBOL != "", ONCOKB_HUGO_SYMBOL, Hugo_Symbol)]
M[, protein_change := fifelse(ONCOKB_PROTEIN_CHANGE != "", ONCOKB_PROTEIN_CHANGE, sub("^p\\.", "", HGVSp_Short))]
tsg <- drivers[role == "TSG", gene]
M[, evidence := fcase(ONCOGENIC %in% ONC, paste("OncoKB", ONCOGENIC),
                      gene %in% tsg & gene == Hugo_Symbol & Variant_Classification %in% TRUNC &   # VEP's truncation must be in
                        ONCOGENIC %in% c("Unknown", "Inconclusive", ""),                          # the same gene (not a nested one)
                      "truncating in driver-list TSG (no OncoKB verdict)",
                      default = "")]
setcolorder(M, c("patient", "gene", "protein_change", "ONCOGENIC", "evidence"))
setorder(M, patient, Chromosome, Start_Position)
fwrite(M, file.path(D, "oncokb_mutations.tsv"), sep = "\t", quote = FALSE)
n_diff <- M[ONCOKB_HUGO_SYMBOL != "" & ONCOKB_HUGO_SYMBOL != Hugo_Symbol, .N]
msg(nrow(M), "mutations:", paste(names(table(M$ONCOGENIC)), table(M$ONCOGENIC), collapse = ", "),
    "|", n_diff, "where OncoKB's gene differs from VEP's")

# ---------------------------------------------------------------- copy number
ck <- rd("private", "cna_keys.tsv")
ac <- rd("annotated", "cna.oncokb.tsv")
if (nrow(ac) != nrow(ck)) stop("annotated CNA rows do not match the query (rerun step 2)")
ac[, patient := ids$patient[match(Tumor_Sample_Barcode, ids$query_sample)]]
C <- merge(ck, ac[, c("patient", "Hugo_Symbol", OKB_COLS), with = FALSE],
           by.x = c("patient", "gene"), by.y = c("patient", "Hugo_Symbol"))
if (nrow(C) != nrow(ck)) stop("could not match every CNA answer to its query")
C[, evidence := fifelse(ONCOGENIC %in% ONC, paste("OncoKB", ONCOGENIC), "")]
setorder(C, patient, gene)
fwrite(C, file.path(D, "oncokb_cna.tsv"), sep = "\t", quote = FALSE)
msg(nrow(C), "CN events:", paste(names(table(C$ONCOGENIC)), table(C$ONCOGENIC), collapse = ", "))

# ---------------------------------------------------------------- driver events
EV <- rbind(
  M[evidence != "", .(patient, gene, event = "mut", detail = protein_change, evidence, ONCOGENIC, MUTATION_EFFECT,
                      HIGHEST_LEVEL, vaf, cn_source = NA_character_)],
  C[evidence != "", .(patient, gene, event = state, detail = state, evidence, ONCOGENIC, MUTATION_EFFECT,
                      HIGHEST_LEVEL, vaf = NA_character_, cn_source)])
EV[, on_driver_list := gene %in% drivers$gene]
setorder(EV, patient, -on_driver_list, gene)
fwrite(EV, file.path(D, "driver_events.tsv"), sep = "\t", quote = FALSE)

ord <- c("mut", "amp", "homdel")
per_gene <- EV[on_driver_list == TRUE, .(value = paste(intersect(ord, event), collapse = ";")), by = .(patient, gene)]
W <- dcast(per_gene, patient ~ gene, value.var = "value", fill = "")
W <- merge(data.table(patient = ids$patient), W, by = "patient", all.x = TRUE)
for (g in drivers$gene) { if (!g %in% names(W)) W[, (g) := ""]; set(W, which(is.na(W[[g]])), g, "") }
cnt <- EV[, .(n_oncogenic_drivers = uniqueN(gene[on_driver_list]), n_oncogenic_events_all = .N,
              other_oncogenic_genes = paste(sort(unique(gene[!on_driver_list])), collapse = ",")), by = patient]
W <- merge(W, cnt, by = "patient", all.x = TRUE)
W[is.na(n_oncogenic_drivers), `:=`(n_oncogenic_drivers = 0L, n_oncogenic_events_all = 0L, other_oncogenic_genes = "")]
lead <- c("patient", "n_oncogenic_drivers", "n_oncogenic_events_all", "other_oncogenic_genes")
if (nzchar(opt$coverage)) {   # empty driver cells with < callable_min % callable coding bases -> "low coverage"
  source(opt$common)
  det <- read_detectability(opt$coverage, as.numeric(opt$callable_min))[assessable == FALSE]
  det <- det[gene %in% drivers[grepl("mut", alteration), gene]]   # amplification-only genes come from CN, never masked
  for (g in intersect(drivers$gene, unique(det$gene))) {
    i <- which(W[[g]] == "" & W$patient %in% det[gene == g, patient])
    if (length(i)) set(W, i, g, "low coverage")
  }
  W[, n_driver_genes_low_coverage := rowSums(as.matrix(.SD) == "low coverage"), .SDcols = drivers$gene]
  lead <- c(lead, "n_driver_genes_low_coverage")
  msg("coverage:", sum(W$n_driver_genes_low_coverage), "patient x driver-gene cells marked low coverage (<", opt$callable_min, "% of coding bases callable)")
}
if (nzchar(opt$lowsupport)) {   # weak evidence for a mutation the consensus misses (tp53_check lowsupport)
  lf <- opt$lowsupport
  if (dir.exists(lf)) lf <- list.files(lf, "_low_support\\.tsv$", full.names = TRUE, recursive = TRUE)
  if (length(lf) != 1 || !file.exists(lf)) stop("lowsupport=: need one *_low_support.tsv (found ", length(lf), ")")
  lw <- unique(fread(lf, sep = "\t", colClasses = "character")[gene %in% drivers$gene & patient %in% W$patient, .(patient, gene)])
  W[, n_driver_genes_low_support := 0L]
  for (k in seq_len(nrow(lw))) {
    i <- which(W$patient == lw$patient[k]); g <- lw$gene[k]; v <- W[[g]][i]
    if (grepl("(^|;)mut($|;)", v)) next                               # a confirmed mutation already
    if (v == "low coverage" && "n_driver_genes_low_coverage" %in% names(W))
      set(W, i, "n_driver_genes_low_coverage", W$n_driver_genes_low_coverage[i] - 1L)
    set(W, i, g, if (v %in% c("", "low coverage")) "mut (low support)" else paste0("mut (low support);", v))
    set(W, i, "n_driver_genes_low_support", W$n_driver_genes_low_support[i] + 1L)
  }
  lead <- c(lead, "n_driver_genes_low_support")
  msg("low support:", sum(W$n_driver_genes_low_support), "patient x driver-gene cells marked mut (low support)")
}
setcolorder(W, c(lead, drivers$gene))
fwrite(W, file.path(D, "drivers_per_patient.tsv"), sep = "\t", quote = FALSE)

ver <- rbind(fread(file.path(D, "annotated", "mutations.oncokb.maf.version"), header = FALSE, sep = "\t", quote = FALSE),
             data.table(V1 = c("query_mutations", "query_cna", "driver_rule"),
                        V2 = c(nrow(M), nrow(C), "OncoKB Oncogenic/Likely Oncogenic, or truncating in a driver-list TSG with no OncoKB verdict")))
setnames(ver, c("item", "value"))
fwrite(ver, file.path(D, "oncokb_version.tsv"), sep = "\t", quote = FALSE)

freq <- EV[on_driver_list == TRUE, .(n_patients = uniqueN(patient)), by = gene][order(-n_patients)]
msg("driver events:", nrow(EV), "(", sum(EV$on_driver_list), "in driver-list genes ); patients with >=1 driver:",
    sum(W$n_oncogenic_drivers > 0), "of", nrow(W))
msg("most altered drivers:", paste(head(freq[, sprintf("%s %d", gene, n_patients)], 10), collapse = ", "))
msg("wrote", file.path(D, "drivers_per_patient.tsv"))
