#!/usr/bin/env Rscript
# OncoKB step 1 of 3: build de-identified query files from the figure-inputs bundle.
# Only these query files leave the machine (step 2, oncokb_run.py); the key that links them back to patients
# (id_map.tsv) never does.
#
#   Rscript oncokb_prep.R inputs=<figure_inputs bundle> out=<oncokb dir> gene_list=<cancerGeneList.txt>
#
# Arguments (key=value):
#   inputs=        unpacked figure-inputs bundle (pairs.tsv, snv/, ascat/, cnvkit/, csq_format.txt)      [required]
#   out=           output folder (query files go to out/query/, the patient key to out/private/)        [oncokb]
#   gene_list=     OncoKB cancerGeneList.txt (downloaded by oncokb.sbatch; no patient data involved).
#                  Copy-number queries are limited to genes with "OncoKB Annotated" = Yes.            [required]
#   clinical=      CSV/TSV with patient_id (or patient) and sex (XX/XY), used to correct CNVkit's male chrX
#                  [master samplesheet, as in wgs_figures.R]
#   cn=            cnvkit / auto, amp_ratio=, max_homdel_mb=: same meaning and defaults as wgs_figures.R,
#                  so the amp/homdel calls match the oncoprint                                  [cnvkit, 2, 20]
#
# What is sent (out/query/):
#   mutations.maf  query_id, Tumor_Sample_Barcode (random S01..Snn), Hugo_Symbol, Variant_Classification,
#                  Chromosome, Start_Position, End_Position, Reference_Allele, Tumor_Seq_Allele1/2.
#                  Rows: protein-altering coding changes + splice sites (same classes as the oncoprint), and TERT
#                  promoter variants. No read counts, VAFs or patient IDs.
#   cna.tsv        Tumor_Sample_Barcode, Hugo_Symbol, Copy_Number_Alteration (2 = amplification, -2 = deep deletion)
# Kept local (out/private/): id_map.tsv (patient <-> Sxx), mutation_keys.tsv (query_id -> patient + variant details).

suppressPackageStartupMessages(library(data.table))
options(warn = 1)

args <- commandArgs(trailingOnly = TRUE)
script_dir <- tryCatch(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))),
                       error = function(e) ".")
opt <- list(out = "oncokb", cn = "cnvkit",
            clinical = file.path(script_dir, "../../../HNSCC_pipeline_build/master_samplesheet.csv"), amp_ratio = "2", max_homdel_mb = "20",
            common = file.path(script_dir, "..", "wgs_figures", "wgs_common.R"))
for (a in args) { kv <- regmatches(a, regexpr("=", a), invert = TRUE)[[1]]; opt[[kv[1]]] <- kv[2] }
if (is.null(opt$inputs) || is.null(opt$gene_list)) stop("usage: Rscript oncokb_prep.R inputs=<bundle> gene_list=<cancerGeneList.txt> [out=...]")
if (!opt$cn %in% c("auto", "cnvkit")) stop("cn= must be auto or cnvkit")
source(opt$common)   # read_snvs(), to_maf(), read_cn(), gene_coords_hg38(), gene_cn(), NONSYN

IN <- normalizePath(opt$inputs); OUT <- opt$out
CHROMS <- paste0("chr", c(1:22, "X"))   # as in wgs_figures.R
dir.create(file.path(OUT, "query"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "private"), recursive = TRUE, showWarnings = FALSE)
Sys.chmod(file.path(OUT, "private"), "0700")

pairs <- fread(file.path(IN, "pairs.tsv"))
stopifnot(all(c("pair", "patient", "tumor", "normal") %in% names(pairs)))
if (!file.exists(opt$clinical)) stop("clinical file not found: ", opt$clinical, " (set clinical=; needs patient_id and sex)")
clin <- fread(opt$clinical)
pcol <- intersect(c("patient_id", "patient"), names(clin))[1]
if (is.na(pcol) || !"sex" %in% names(clin)) stop(opt$clinical, " needs patient_id (or patient) and sex columns")
pairs[, sex := as.character(clin$sex[match(patient, clin[[pcol]])])]
msg("sex:", paste(names(table(pairs$sex, useNA = "ifany")), table(pairs$sex, useNA = "ifany"), collapse = ", "))

# ---------------------------------------------------------------- new IDs for the lookup
# random order, so S-numbers do not follow patient order; regenerated on every run
ids <- data.table(patient = sample(unique(pairs$patient)))
ids[, query_sample := sprintf("S%02d", .I)]
setorder(ids, patient)
fwrite(ids, file.path(OUT, "private", "id_map.tsv"), sep = "\t", quote = FALSE)

# ---------------------------------------------------------------- mutations
V <- read_snvs(IN, pairs, CHROMS)
MAF <- to_maf(V)
# TERT promoter hotspots (C228T / C250T, hg38 chr5:1,295,113 / 1,295,135) sit upstream of the gene (5'Flank)
tert_prom <- MAF$Hugo_Symbol == "TERT" & MAF$Variant_Classification == "5'Flank" &
  MAF$Chromosome == "chr5" & MAF$Start_Position >= 1295000 & MAF$Start_Position <= 1295300
Q <- MAF[Variant_Classification %in% NONSYN | tert_prom]
Q[, query_id := sprintf("Q%06d", .I)]
Q[, query_sample := ids$query_sample[match(Tumor_Sample_Barcode, ids$patient)]]
stopifnot(!anyNA(Q$query_sample))

keys <- Q[, .(query_id, patient = Tumor_Sample_Barcode, vid, Hugo_Symbol, Chromosome, Start_Position, End_Position,
              Reference_Allele, Tumor_Seq_Allele2, Variant_Classification, Variant_Type, HGVSp_Short,
              t_ref_count, t_alt_count, vaf)]
fwrite(keys, file.path(OUT, "private", "mutation_keys.tsv"), sep = "\t", quote = FALSE)
send_mut <- Q[, .(query_id, Tumor_Sample_Barcode = query_sample, Hugo_Symbol, Variant_Classification, Chromosome,
                  Start_Position, End_Position, Reference_Allele, Tumor_Seq_Allele1 = Reference_Allele,
                  Tumor_Seq_Allele2)]
fwrite(send_mut, file.path(OUT, "query", "mutations.maf"), sep = "\t", quote = FALSE)
msg(nrow(send_mut), "mutations to query (", sum(tert_prom), "TERT promoter ) from", nrow(MAF), "consensus calls")

# ---------------------------------------------------------------- copy number
gl <- fread(opt$gene_list, sep = "\t", quote = "")
need <- c("Hugo Symbol", "OncoKB Annotated")
if (!all(need %in% names(gl))) stop(opt$gene_list, " lacks columns: ", paste(setdiff(need, names(gl)), collapse = ", "))
okb_genes <- gl[`OncoKB Annotated` == "Yes", `Hugo Symbol`]
CN <- read_cn(IN, pairs, CHROMS, opt$cn, as.numeric(opt$amp_ratio), as.numeric(opt$max_homdel_mb))
GC <- gene_coords_hg38(CHROMS)
nocoord <- setdiff(okb_genes, GC$gene)
if (length(nocoord)) msg(length(nocoord), "OncoKB genes have no hg38 coordinates under that symbol (no CN query):",
                         paste(head(nocoord, 15), collapse = ", "), if (length(nocoord) > 15) "...")
G <- gene_cn(CN$seg, GC, okb_genes)
G <- merge(G, CN$pp[, .(patient, cn_source)], by = "patient", all.x = TRUE)
fwrite(G, file.path(OUT, "private", "cna_keys.tsv"), sep = "\t", quote = FALSE)
send_cna <- G[, .(Tumor_Sample_Barcode = ids$query_sample[match(patient, ids$patient)], Hugo_Symbol = gene,
                  Copy_Number_Alteration = fifelse(state == "amp", 2L, -2L))]
fwrite(send_cna, file.path(OUT, "query", "cna.tsv"), sep = "\t", quote = FALSE)
msg(nrow(send_cna), "gene-level CN events to query (", sum(G$state == "amp"), "amp,", sum(G$state == "homdel"),
    "homdel) over", length(okb_genes), "OncoKB genes; CN source:",
    paste(names(table(CN$pp$cn_source)), table(CN$pp$cn_source), collapse = ", "))
fwrite(CN$pp, file.path(OUT, "private", "cn_source.tsv"), sep = "\t", quote = FALSE)
msg("wrote", file.path(OUT, "query"), "and", file.path(OUT, "private"))
