#!/usr/bin/env Rscript
# Germline table (report table S03) from germline_extract.sbatch output.
#
#   Rscript wgs_report/germline_table.R germline=<germline folder> out=<file.tsv> \
#     [panels=<folder>] [drivers=<hnscc_drivers.tsv>] [biogenesis=<circrna_biogenesis_genes.csv>] \
#     [af_max=0.001] [stars_min=0]
#
# germline=   the folder germline_extract.sbatch produced: <normal>.germline_candidates.vcf.gz (+ .tbi),
#             <patient>.tumor_ad.tsv, samples.tsv, germline_extract_summary.tsv
# out=        output TSV (default: <germline>/germline_variants.tsv)
# panels=     folder of panel files, one gene symbol per line, "#" comments (default: wgs_report/panels)
# af_max=     population AF cutoff for a predicted-LoF variant with no ClinVar P/LP verdict          [0.001]
# stars_min=  minimum ClinVar review stars for a P/LP verdict to count on its own (0 = any)          [0]
#
# A variant is reported when its gene is on one of the panels AND either
#   (a) ClinVar calls it pathogenic / likely pathogenic (CLNSIG, conflicting verdicts excluded), or
#   (b) it is predicted loss-of-function (stop gained, frameshift, canonical splice, start lost) and its
#       population frequency is below af_max.
# The extraction step already kept only PASS, non-reference, protein-altering/splice or ClinVar P/LP calls.
#
# GERMLINE DATA ARE IDENTIFYING. Keep the output in private institutional storage and check the IRB/consent
# terms before sharing any finding. Never commit it or put it in a repository.
suppressPackageStartupMessages(library(data.table))
options(warn = 1)
msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")

args <- commandArgs(trailingOnly = TRUE)
script_dir <- tryCatch(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))), error = function(e) ".")
opt <- list(out = "", panels = file.path(script_dir, "panels"), af_max = "0.001", stars_min = "0",
            drivers = file.path(script_dir, "../wgs_figures/hnscc_drivers.tsv"), biogenesis = "")
for (a in args) { kv <- regmatches(a, regexpr("=", a), invert = TRUE)[[1]]; opt[[kv[1]]] <- kv[2] }
if (is.null(opt$germline)) stop("usage: Rscript germline_table.R germline=<folder> [out=...] (see the header)")
if (!nzchar(opt$biogenesis)) {
  cand <- file.path(script_dir, c("../docs/circrna_biogenesis_genes.csv", "../circrna_biogenesis_genes.csv"))
  opt$biogenesis <- c(cand[file.exists(cand)], "")[1]
}
GL <- normalizePath(opt$germline)
OUT <- if (nzchar(opt$out)) opt$out else file.path(GL, "germline_variants.tsv")
AF_MAX <- as.numeric(opt$af_max); STARS_MIN <- as.numeric(opt$stars_min)

LOF <- c("stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant", "start_lost")

# ---------------------------------------------------------------- panels
read_panel <- function(f) {
  g <- grep("^#", readLines(f), value = TRUE, invert = TRUE)
  g <- trimws(g); g <- g[nzchar(g) & g != "gene"]
  unique(g)
}
PANELS <- list()
if (dir.exists(opt$panels)) {
  for (f in list.files(opt$panels, "\\.tsv$", full.names = TRUE)) {
    nm <- if (grepl("^acmg", basename(f))) "ACMG SF" else if (grepl("^cpg", basename(f))) "CPG" else
      sub("\\.tsv$", "", basename(f))
    PANELS[[nm]] <- read_panel(f)
  }
}
if (file.exists(opt$drivers)) PANELS[["HNSCC driver"]] <- fread(opt$drivers, sep = "\t", fill = TRUE)$gene
if (nzchar(opt$biogenesis) && file.exists(opt$biogenesis)) PANELS[["circ biogenesis"]] <- fread(opt$biogenesis)$gene
if (!length(PANELS)) stop("no panels found (panels=, drivers=, biogenesis=)")
GENES <- sort(unique(unlist(PANELS)))
msg("panels:", paste(sprintf("%s %d", names(PANELS), lengths(PANELS)), collapse = ", "), "->", length(GENES), "genes")

panel_of <- function(g) vapply(g, function(x) paste(names(PANELS)[vapply(PANELS, function(p) x %in% p, TRUE)],
                                                    collapse = "; "), "")

# ---------------------------------------------------------------- ClinVar review status -> stars
clinvar_stars <- function(rev) {
  r <- tolower(gsub("[_,]+", " ", rev))
  data.table::fcase(
    grepl("practice guideline", r), 4L,
    grepl("reviewed by expert panel", r), 3L,
    grepl("criteria provided", r) & grepl("multiple submitters", r) & grepl("no conflicts", r), 2L,
    grepl("criteria provided", r), 1L,
    default = 0L)
}
# INFO field -> named value (first match); CSQ is handled separately
info_get <- function(info, key) {
  m <- regexpr(paste0("(^|;)", key, "=[^;]*"), info)   # regmatches() returns only the hits, in order
  out <- rep(NA_character_, length(info))
  out[m > 0] <- sub(paste0("^;?", key, "="), "", regmatches(info, m))
  out
}

# ---------------------------------------------------------------- one patient
read_one <- function(patient, normal) {
  f <- file.path(GL, paste0(normal, ".germline_candidates.vcf.gz"))
  if (!file.exists(f)) { msg("WARNING: no VCF for", patient); return(NULL) }
  # the header carries one ##contig line per GRCh38 contig (thousands), so read it all, stopping at #CHROM
  hdr <- system(sprintf("gzip -dc %s | sed -n '/^#CHROM/q;p' | grep '^##INFO=<ID=CSQ' || true", shQuote(f)),
                intern = TRUE)
  if (!length(hdr)) stop("no CSQ header in ", f)
  csq_fields <- strsplit(sub(".*Format: ", "", sub("\">$", "", hdr[1])), "|", fixed = TRUE)[[1]]
  v <- fread(cmd = sprintf("gzip -dc %s | grep -v '^##'", shQuote(f)), sep = "\t", quote = "",
             colClasses = "character")
  setnames(v, 1, "CHROM"); setnames(v, ncol(v), "SAMPLE")
  if (!nrow(v)) return(NULL)
  # CSQ: one block per transcript; keep the MANE Select block, else the canonical one, else the first
  csq <- info_get(v$INFO, "CSQ")
  blocks <- strsplit(csq, ",", fixed = TRUE)
  idx_sym <- match("SYMBOL", csq_fields); idx_mane <- match("MANE_SELECT", csq_fields)
  idx_can <- match("CANONICAL", csq_fields)
  pick <- function(bs) {
    if (length(bs) == 1) return(bs)
    p <- strsplit(bs, "|", fixed = TRUE)
    mane <- vapply(p, function(x) length(x) >= idx_mane && nzchar(x[idx_mane]), TRUE)
    if (any(mane)) return(bs[which(mane)[1]])
    can <- vapply(p, function(x) length(x) >= idx_can && identical(x[idx_can], "YES"), TRUE)
    if (any(can)) return(bs[which(can)[1]])
    bs[1]
  }
  best <- vapply(blocks, pick, "")
  parts <- strsplit(best, "|", fixed = TRUE)
  fld <- function(name) {
    i <- match(name, csq_fields)
    if (is.na(i)) return(rep(NA_character_, length(parts)))
    vapply(parts, function(x) if (length(x) >= i && nzchar(x[i])) x[i] else NA_character_, "")
  }
  d <- data.table(patient = patient, normal_id = normal,
                  chrom = v$CHROM, pos = as.integer(v$POS), ref = v$REF, alt = v$ALT,
                  gene = fld("SYMBOL"), consequence = fld("Consequence"), impact = fld("IMPACT"),
                  transcript = fld("Feature"), mane = fld("MANE_SELECT"),
                  hgvsc = sub("^[^:]*:", "", fld("HGVSc")), hgvsp = sub("^[^:]*:", "", fld("HGVSp")),
                  existing_variation = fld("Existing_variation"),
                  gnomad_e_af = suppressWarnings(as.numeric(fld("gnomADe_AF"))),
                  gnomad_g_af = suppressWarnings(as.numeric(fld("gnomADg_AF"))),
                  max_af = suppressWarnings(as.numeric(fld("MAX_AF"))),
                  vep_clin_sig = fld("CLIN_SIG"),
                  clinvar_sig = info_get(v$INFO, "CLNSIG"),
                  clinvar_review = info_get(v$INFO, "CLNREVSTAT"),
                  clinvar_disease = info_get(v$INFO, "CLNDN"))
  d <- d[gene %in% GENES]
  if (!nrow(d)) return(NULL)
  # normal genotype / depth / VAF from the sample column
  fmt <- strsplit(v$FORMAT[d[, .I]], ":", fixed = TRUE)
  val <- strsplit(v$SAMPLE[d[, .I]], ":", fixed = TRUE)
  getf <- function(key) mapply(function(f, s) { i <- match(key, f); if (is.na(i) || length(s) < i) NA_character_ else s[i] },
                               fmt, val, USE.NAMES = FALSE)
  ad <- getf("AD")
  d[, `:=`(genotype = getf("GT"), n_depth = suppressWarnings(as.integer(getf("DP"))),
           n_alt = suppressWarnings(as.integer(vapply(strsplit(ad, ",", fixed = TRUE),
                                                      function(x) if (length(x) >= 2) x[2] else NA_character_, ""))))]
  d[, n_vaf := round(n_alt / pmax(n_depth, 1), 4)]
  # tumor allele depth at the same site (mpileup output: alts include <*>, counts are ref,alt1,...)
  tf <- file.path(GL, paste0(patient, ".tumor_ad.tsv"))
  if (file.exists(tf)) {
    t <- fread(tf, sep = "\t", colClasses = "character")
    t[, pos := as.integer(pos)]
    t[, alt_list := lapply(strsplit(alts, ",", fixed = TRUE), function(x) x)]
    t[, ad_list := lapply(strsplit(tumor_ad, ",", fixed = TRUE), function(x) suppressWarnings(as.integer(x)))]
    key <- paste(t$chrom, t$pos, t$ref)
    d[, k := paste(chrom, pos, ref)]
    i <- match(d$k, key)
    d[, t_depth := suppressWarnings(as.integer(t$tumor_depth[i]))]
    # mpileup lists only the alleles it saw, so a covered site whose ALT is absent has 0 supporting reads
    d[, t_alt := mapply(function(ii, a) {
      if (is.na(ii)) return(NA_integer_)
      j <- match(a, t$alt_list[[ii]])          # counts are ref first, then the ALTs in order
      if (is.na(j)) return(0L)
      if (length(t$ad_list[[ii]]) < j + 1) NA_integer_ else t$ad_list[[ii]][j + 1]
    }, i, d$alt)]
    d[, t_vaf := round(t_alt / pmax(t_depth, 1), 4)][, k := NULL]
  } else {
    d[, `:=`(t_depth = NA_integer_, t_alt = NA_integer_, t_vaf = NA_real_)]
  }
  d
}

# ---------------------------------------------------------------- all patients
sheet <- fread(file.path(GL, "samples.tsv"), sep = "\t", header = FALSE, colClasses = "character")
setnames(sheet, 1:2, c("patient", "normal"))
msg(nrow(sheet), "patients")
all <- rbindlist(lapply(seq_len(nrow(sheet)), function(i) {
  d <- read_one(sheet$patient[i], sheet$normal[i])
  if (!is.null(d)) msg(" ", sheet$patient[i], ":", nrow(d), "candidates in panel genes")
  d
}), use.names = TRUE, fill = TRUE)
if (!nrow(all)) stop("no candidate variants in any panel gene")

# ---------------------------------------------------------------- report filter
all[, af := pmax(gnomad_e_af, gnomad_g_af, na.rm = TRUE)]
all[is.na(af), af := max_af]
all[, clinvar_stars := clinvar_stars(fifelse(is.na(clinvar_review), "", clinvar_review))]
all[, clinvar_plp := !is.na(clinvar_sig) & grepl("athogenic", clinvar_sig) &
      !grepl("onflicting", clinvar_sig) & clinvar_stars >= STARS_MIN]
all[, lof := vapply(strsplit(consequence, "&", fixed = TRUE), function(x) any(x %in% LOF), TRUE)]
all[, rare_lof := lof & (is.na(af) | af < AF_MAX)]
all[, common_in_gnomad := !is.na(af) & af >= 0.01]   # e.g. HFE p.C282Y: ClinVar P/LP but a common allele
all[, reason := fcase(clinvar_plp & rare_lof, "ClinVar P/LP + predicted LoF",
                      clinvar_plp, "ClinVar P/LP",
                      rare_lof, sprintf("predicted LoF, AF < %g", AF_MAX),
                      default = "")]
rep <- all[nzchar(reason)]
rep[, panel := panel_of(gene)]
# how many tumors in this cohort carry the same variant: a rare variant seen in many of 30 unrelated
# patients is almost always a mapping/calling artifact, not a real finding
rep[, n_patients := uniqueN(patient), by = .(chrom, pos, ref, alt)]
# Orthogonal check: a real germline variant is in the tumor's reads too (at ~50% for a het), so a call with
# good tumor depth and no supporting read is almost certainly a false positive in the normal.
rep[, tumor_support := fcase(is.na(t_depth) | t_depth < 10, "uncertain (tumor depth < 10)",
                             !is.na(t_alt) & t_alt > 0, "yes",
                             default = "no (0 of >=10 tumor reads)")]
# Strelka het calls should sit near 0.5; a VAF far below that at decent depth is another artifact sign
rep[, normal_vaf_ok := is.na(n_vaf) | n_vaf >= 0.25]
setorder(rep, patient, chrom, pos)
cols <- c("patient", "normal_id", "gene", "panel", "chrom", "pos", "ref", "alt", "consequence", "impact",
          "hgvsc", "hgvsp", "transcript", "mane", "existing_variation", "genotype", "n_depth", "n_alt", "n_vaf",
          "t_depth", "t_alt", "t_vaf", "af", "gnomad_e_af", "gnomad_g_af", "max_af",
          "clinvar_sig", "clinvar_review", "clinvar_stars", "clinvar_disease", "vep_clin_sig",
          "common_in_gnomad", "n_patients", "tumor_support", "normal_vaf_ok", "reason")
fwrite(rep[, ..cols], OUT, sep = "\t")
msg("reported", nrow(rep), "variants in", uniqueN(rep$patient), "of", nrow(sheet), "patients ->", OUT)
rec <- unique(rep[n_patients >= 3, .(gene, hgvsc, af, n_patients)])[order(-n_patients)]
if (nrow(rec)) {
  msg("  WARNING: recurrent in >= 3 of the cohort's unrelated patients - check these for artifacts:")
  for (i in seq_len(nrow(rec))) msg("   ", rec$gene[i], rec$hgvsc[i], "in", rec$n_patients[i], "patients, gnomAD AF", rec$af[i])
}
msg("  tumor support:", paste(sprintf("%s %d", names(table(rep$tumor_support)), as.integer(table(rep$tumor_support))), collapse = ", "))
msg("  common in gnomAD (AF >= 1%):", rep[common_in_gnomad == TRUE, .N], "of", nrow(rep))
msg("  by reason:", paste(sprintf("%s %d", names(table(rep$reason)), as.integer(table(rep$reason))), collapse = ", "))
msg("  genes:", paste(head(sort(table(rep$gene), decreasing = TRUE), 12) |>
                        (\(x) sprintf("%s %d", names(x), as.integer(x)))() , collapse = ", "))
cat("\nGermline data are identifying: keep", OUT, "in private institutional storage only.\n")
