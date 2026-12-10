#!/usr/bin/env Rscript
# HPV_WGS_TABLES — cohort HPV tables from per-sample VIRUSBreakend output (HPV_DETECTION, WGS branch).
# Base R only (runs in a plain R container). Ported from the batch1_final prototype
# (notes/sarek/hpv_detection/hpv_detection.sbatch merge step + hpv_results_table.R, 2026-12-08).
#
#   hpv_wgs_tables.R --dir . --outdir out [--min_copies 1.5] [--high_copies 5] [--int_min_support 5] [--int_min_mapq 30]
#
# Input (in --dir), per WGS sample, written by bin/hpv_virusbreakend_sample.sh:
#   <id>.hpv_sample.tsv                   sample_id patient tissue clinical_hpv total_reads human_depth vb_status
#   <id>.virusbreakend.vcf.summary.tsv    VIRUSBreakend summary (empty file: no virus passed its minimum)
#   <id>.integrations_raw.tsv             CHROM POS ALT QUAL FILTER BEALN VF BVF (bcftools query of the VCF)
#
# Output (in --outdir):
#   cohort/hpv_summary.tsv, cohort/hpv_integrations_all.tsv, cohort/hpv_integrations.tsv, cohort/all_viruses.tsv
#   main/hpv_by_patient.csv               one row per patient: clinical vs WGS call, type, integrations, normal,
#                                         other viruses
#   supplemental/hpv_by_sample.csv        one row per CRAM, with notes
#   supplemental/hpv_other_viruses.csv    every non-HPV virus, with the evidence and a first-pass assessment
#
# Rules (decided 2026-12-07/08 on batch1_final; 30/30 agreement with clinical status):
#   HPV copies per cell = viral mean depth / (human depth / 2), not purity-adjusted.
#   Category: none (no HPV) | trace (< min_copies) | HPV+ (low) (< high_copies) | HPV+ (high).
#   WGS HPV+ = HPV+ (low) or HPV+ (high); the call is made on the tumor (clinical status describes the tumor).
#   Integrations kept: >= int_min_support fragments and host MAPQ >= int_min_mapq, any VIRUSBreakend FILTER
#   (its PASS is too strict: 8 of 527 calls). Counts are breakpoints, not separate integration sites.

args <- commandArgs(trailingOnly = TRUE)
opt <- list(dir = ".", outdir = "hpv_tables", min_copies = "1.5", high_copies = "5",
            int_min_support = "5", int_min_mapq = "30")
i <- 1
while (i <= length(args)) {
  key <- sub("^--", "", args[i])
  if (!key %in% names(opt)) stop("unknown option ", args[i])
  opt[[key]] <- args[i + 1]; i <- i + 2
}
MINC <- as.numeric(opt$min_copies); HIGHC <- as.numeric(opt$high_copies)
MINSUP <- as.numeric(opt$int_min_support); MINMQ <- as.numeric(opt$int_min_mapq)
for (d in c("cohort", "main", "supplemental")) dir.create(file.path(opt$outdir, d), recursive = TRUE, showWarnings = FALSE)

rd <- function(f) read.delim(f, check.names = FALSE, stringsAsFactors = FALSE, quote = "", comment.char = "",
                             na.strings = c("NA", "", "."))
num <- function(x) suppressWarnings(as.numeric(x))
is_hpv <- function(x) grepl("papilloma", x, ignore.case = TRUE)
wtsv <- function(d, f) write.table(d, file.path(opt$outdir, f), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
wcsv <- function(d, f) write.csv(d, file.path(opt$outdir, f), row.names = FALSE, na = "NA")

# ---- per-sample inputs ---------------------------------------------------------------------------------------
sfiles <- list.files(opt$dir, pattern = "\\.hpv_sample\\.tsv$", full.names = TRUE)
if (!length(sfiles)) stop("no *.hpv_sample.tsv files in ", opt$dir)
samples <- do.call(rbind, lapply(sfiles, rd))
samples <- samples[order(samples$patient, samples$tissue != "tumor"), ]
if (anyDuplicated(samples$sample_id)) stop("duplicate sample_id in the per-sample files")

av_list <- list(); int_list <- list()
for (k in seq_len(nrow(samples))) {
  s <- samples$sample_id[k]
  f <- file.path(opt$dir, paste0(s, ".virusbreakend.vcf.summary.tsv"))
  if (samples$vb_status[k] == "ok" && file.exists(f) && file.info(f)$size > 0) {
    v <- rd(f)
    names(v) <- sub("^#", "", names(v))          # 2.13.2 names the column rname; older builds #rname
    if (nrow(v)) av_list[[s]] <- cbind(sample_id = s, patient = samples$patient[k], tissue = samples$tissue[k], v)
    # integration calls: virus-side record of each breakpoint; host position from the paired breakend (ALT like
    # N[chr3:123[) or, for single breakends, the first host alignment in BEALN (chr:pos|strand|cigar|mapq)
    fi <- file.path(opt$dir, paste0(s, ".integrations_raw.tsv"))
    q <- if (file.exists(fi)) rd(fi) else NULL
    if (!is.null(q) && nrow(q)) {
      type <- setNames(v$name_assigned, v$rname)
      q <- q[q$CHROM %in% names(type) | !grepl("^chr", q$CHROM), ]   # drop host-side records of paired calls
      if (nrow(q)) {
        out <- lapply(seq_len(nrow(q)), function(r) {
          chrom <- NA; pos <- NA; mq <- NA
          parts <- strsplit(gsub("[][]", "|", q$ALT[r]), "|", fixed = TRUE)[[1]]
          partner <- if (length(parts) > 2) grep(":[0-9]+$", parts[2:(length(parts) - 1)], value = TRUE) else character(0)
          if (length(partner)) { partner <- tail(partner, 1); pos <- sub(".*:", "", partner); chrom <- sub(":[0-9]+$", "", partner) }
          if (!is.na(q$BEALN[r])) {
            e <- strsplit(strsplit(q$BEALN[r], ",", fixed = TRUE)[[1]][1], "|", fixed = TRUE)[[1]]
            if (length(e) >= 4 && nzchar(e[4])) mq <- e[4]
            if (!length(partner)) { chrom <- sub(":[0-9]+$", "", e[1]); pos <- sub(".*:", "", e[1]) }
          }
          vf <- num(q$VF[r]); bvf <- num(q$BVF[r])
          data.frame(patient = samples$patient[k], sample = samples$tissue[k], sample_id = s, chrom = chrom,
                     pos = num(pos), hpv_type = if (q$CHROM[r] %in% names(type)) type[[q$CHROM[r]]] else tail(v$name_assigned, 1),
                     hpv_pos = q$POS[r], support = max(c(vf, bvf, 0), na.rm = TRUE), qual = q$QUAL[r],
                     host_mapq = num(mq), filter = q$FILTER[r], stringsAsFactors = FALSE)
        })
        int_list[[s]] <- do.call(rbind, out)
      }
    }
  }
}
int_cols <- c("patient", "sample", "sample_id", "chrom", "pos", "hpv_type", "hpv_pos", "support", "qual", "host_mapq", "filter")
ia <- if (length(int_list)) do.call(rbind, int_list) else setNames(data.frame(matrix(nrow = 0, ncol = 11)), int_cols)
rownames(ia) <- NULL
ia$kept <- !is.na(ia$support) & ia$support >= MINSUP & !is.na(ia$host_mapq) & ia$host_mapq >= MINMQ
av <- if (length(av_list)) do.call(rbind, av_list) else NULL
if (!is.null(av)) rownames(av) <- NULL

wtsv(ia[, int_cols], "cohort/hpv_integrations_all.tsv")
wtsv(ia[ia$kept, int_cols], "cohort/hpv_integrations.tsv")
if (!is.null(av)) wtsv(av, "cohort/all_viruses.tsv") else writeLines("sample_id\tpatient\ttissue", file.path(opt$outdir, "cohort/all_viruses.tsv"))

# ---- per-sample HPV summary (the papillomavirus with the most reads) -----------------------------------------
hs <- do.call(rbind, lapply(seq_len(nrow(samples)), function(k) {
  s <- samples$sample_id[k]; tot <- num(samples$total_reads[k]); hd <- num(samples$human_depth[k])
  rows <- if (is.null(av)) av[0, ] else av[av$sample_id == s, ]
  hp <- rows[is_hpv(rows$name_assigned) | is_hpv(rows$name_genus), ]
  oth <- rows[!(is_hpv(rows$name_assigned) | is_hpv(rows$name_genus)), ]
  other <- if (nrow(oth)) paste(sprintf("%s (%d)", oth$name_assigned, as.integer(oth$numreads)), collapse = ";") else NA
  base <- data.frame(patient = samples$patient[k], sample = samples$tissue[k], sample_id = s, stringsAsFactors = FALSE)
  if (samples$vb_status[k] == "failed")
    return(cbind(base, hpv_type = NA, hpv_reads = NA, total_reads = tot, hpv_rpm = NA, coverage_pct = NA, hpv_depth = NA,
                 human_depth = hd, hpv_copies_per_genome = NA, qc_status = "NO_RESULT", other_viruses = NA))
  if (!nrow(hp))
    return(cbind(base, hpv_type = "none", hpv_reads = 0, total_reads = tot, hpv_rpm = if (!is.na(tot) && tot > 0) 0 else NA,
                 coverage_pct = 0, hpv_depth = 0, human_depth = hd, hpv_copies_per_genome = 0,
                 qc_status = if (samples$vb_status[k] == "no_virus") "NO_VIRUS" else NA, other_viruses = other))
  b <- hp[which.max(num(hp$numreads)), ]
  cbind(base, hpv_type = b$name_assigned, hpv_reads = num(b$numreads), total_reads = tot,
        hpv_rpm = if (!is.na(tot) && tot > 0) round(num(b$numreads) / tot * 1e6, 3) else NA,
        coverage_pct = num(b$coverage), hpv_depth = num(b$meandepth), human_depth = hd,
        hpv_copies_per_genome = if (!is.na(hd) && hd > 0) round(num(b$meandepth) / (hd / 2), 2) else NA,
        qc_status = if (is.na(b$QCStatus) || !nzchar(b$QCStatus)) NA else b$QCStatus, other_viruses = other)
}))
hpv_ia <- ia[is_hpv(ia$hpv_type), ]
hs$n_integrations <- ifelse(hs$qc_status %in% "NO_RESULT", NA, as.integer(table(factor(hpv_ia$sample_id[hpv_ia$kept], levels = hs$sample_id))))
hs$n_integrations_all <- ifelse(hs$qc_status %in% "NO_RESULT", NA, as.integer(table(factor(hpv_ia$sample_id, levels = hs$sample_id))))
wtsv(hs[, c("patient", "sample", "sample_id", "hpv_type", "hpv_reads", "total_reads", "hpv_rpm", "coverage_pct", "hpv_depth",
            "human_depth", "hpv_copies_per_genome", "n_integrations", "qc_status", "other_viruses", "n_integrations_all")],
     "cohort/hpv_summary.tsv")

# ---- results: per sample -------------------------------------------------------------------------------------
short_type <- function(x) ifelse(is.na(x), NA, ifelse(x == "none", "none",
                         ifelse(grepl("type 16|papillomavirus 16$", x, ignore.case = TRUE), "HPV16",
                         ifelse(grepl("papillomavirus 18$|type 18", x, ignore.case = TRUE), "HPV18",
                         sub(".*papillomavirus (type )?", "HPV", x, ignore.case = TRUE)))))
clin_lab <- function(x) ifelse(x == "positive", "HPV+", ifelse(x == "negative", "HPV-", "unknown"))
s <- merge(hs, samples[, c("sample_id", "clinical_hpv")], by = "sample_id")
s$clinical_hpv <- clin_lab(s$clinical_hpv)
s$copies <- num(s$hpv_copies_per_genome)
s$hpv_category <- ifelse(s$qc_status %in% "NO_RESULT" | is.na(s$copies), NA,
                  ifelse(s$hpv_type == "none" | s$copies == 0, "none",
                  ifelse(s$copies >= HIGHC, "HPV+ (high)", ifelse(s$copies >= MINC, "HPV+ (low)", "trace"))))
s$hpv_type_short <- short_type(s$hpv_type)
s$integration_status <- ifelse(is.na(s$hpv_category), NA, ifelse(s$n_integrations > 0, "integrated",
                        ifelse(s$hpv_category %in% c("none", "trace"), "none detected", "none detected (episomal or below detection)")))
kept <- hpv_ia[hpv_ia$kept, ]
kept <- kept[order(-kept$support), ]
s$top_integration_sites <- vapply(s$sample_id, function(id) {
  x <- head(kept[kept$sample_id == id, ], 3)
  if (!nrow(x)) NA_character_ else paste(sprintf("%s:%d (%d fragments)", x$chrom, as.integer(x$pos), as.integer(x$support)), collapse = "; ")
}, "")
tum <- s[s$sample == "tumor", c("patient", "hpv_type_short", "copies")]; names(tum) <- c("patient", "t_type", "t_copies")
s <- merge(s, tum, by = "patient", all.x = TRUE)
# tumor/normal shared integration breakpoints (any call, within 1 kb): tumor cells in the normal sample
cl <- hpv_ia[!is.na(hpv_ia$chrom) & !is.na(hpv_ia$pos), ]
shared <- merge(cl[cl$sample == "tumor", c("patient", "chrom", "pos")], cl[cl$sample == "normal", c("patient", "chrom", "pos")],
                by = c("patient", "chrom"), suffixes = c("_t", "_n"))
shared <- shared[abs(shared$pos_t - shared$pos_n) <= 1000, ]
s$shared_site <- vapply(s$patient, function(p) {
  x <- unique(sprintf("%s:%d", shared$chrom[shared$patient == p], as.integer(shared$pos_n[shared$patient == p])))
  if (length(x)) paste(x, collapse = "; ") else NA_character_ }, "")

notes <- rep("", nrow(s))
add <- function(cond, txt) { txt <- rep_len(txt, nrow(s)); i <- which(cond %in% TRUE)
  notes[i] <<- ifelse(notes[i] == "", txt[i], paste(notes[i], txt[i], sep = "; ")) }
has_hpv <- !(s$hpv_type_short %in% c("none", NA))
is_n <- s$sample == "normal"
add(s$qc_status %in% "NO_VIRUS", "no virus passed VIRUSBreakend's minimum (50 reads, 10% genome coverage)")
add(s$qc_status %in% "NO_RESULT", "no result: VIRUSBreakend task failed")
add(!is_n & s$hpv_category %in% "trace" & s$clinical_hpv == "HPV-",
    "trace HPV in a clinically HPV- tumor: likely cross-sample contamination, not HPV-driven")
add(!is_n & s$hpv_category %in% "HPV+ (low)", "low viral load: confirm with RNA E6/E7 or purity-adjusted copies")
add(is_n & has_hpv & !(s$t_type %in% c("none", NA)) & s$hpv_type_short != s$t_type,
    "normal carries a different HPV type than its tumor: cross-sample contamination likely")
add(is_n & has_hpv & s$t_type %in% c("none", NA), "HPV in normal but not in tumor: likely contamination")
add(is_n & !is.na(s$shared_site), paste0("shares tumor integration site(s) ", s$shared_site, ": tumor cells in the normal sample"))
add(is_n & is.na(s$shared_site) & has_hpv & s$hpv_type_short == s$t_type & s$t_copies >= MINC,
    sprintf("same HPV type as tumor at %.1f%% of tumor load: tumor cells in normal or contamination", 100 * s$copies / s$t_copies))
add(is_n & has_hpv & s$hpv_type_short == s$t_type & s$t_copies < MINC & s$copies > s$t_copies,
    "more HPV in the normal than in its (trace) tumor: source unclear (contamination, or HPV in normal mucosa)")
add(!is.na(s$other_viruses), paste0("other viruses: ", s$other_viruses, " (see hpv_other_viruses.csv)"))
s$notes <- notes

s <- s[order(s$patient, s$sample != "tumor"), ]
by_sample <- data.frame(patient = s$patient, sample = s$sample, sample_id = s$sample_id, clinical_hpv = s$clinical_hpv,
  hpv_category = s$hpv_category, hpv_type = s$hpv_type_short, hpv_reads = s$hpv_reads, hpv_reads_per_million = s$hpv_rpm,
  hpv_genome_coverage_pct = s$coverage_pct, hpv_copies_per_cell = s$copies, human_depth = s$human_depth,
  integration_status = s$integration_status, n_integrations = s$n_integrations, n_integration_calls_all = s$n_integrations_all,
  top_integration_sites = s$top_integration_sites, notes = s$notes, stringsAsFactors = FALSE)
wcsv(by_sample, "supplemental/hpv_by_sample.csv")

# ---- non-HPV viruses -------------------------------------------------------------------------------------------
ov <- if (is.null(av)) NULL else av[!(is_hpv(av$name_assigned) | is_hpv(av$name_genus)), ]
if (!is.null(ov) && nrow(ov)) {
  oi <- ia[!is_hpv(ia$hpv_type), ]
  ov <- data.frame(sample_id = ov$sample_id, patient = ov$patient, tissue = ov$tissue, virus = ov$name_assigned,
                   genus = ov$name_genus, reference = ov$reference, reads = num(ov$numreads), genome_length = num(ov$endpos),
                   covered_bp = num(ov$covbases), coverage_pct = num(ov$coverage), mean_depth = num(ov$meandepth),
                   mean_mapq = num(ov$meanmapq), qc_status = ov$QCStatus, stringsAsFactors = FALSE)
  ov$n_calls_all <- vapply(seq_len(nrow(ov)), function(r) sum(oi$sample_id == ov$sample_id[r] & oi$hpv_type == ov$virus[r]), 0L)
  ov$n_calls_kept <- vapply(seq_len(nrow(ov)), function(r) sum(oi$kept & oi$sample_id == ov$sample_id[r] & oi$hpv_type == ov$virus[r]), 0L)
  ov$top_call <- vapply(seq_len(nrow(ov)), function(r) {
    x <- oi[oi$sample_id == ov$sample_id[r] & oi$hpv_type == ov$virus[r], ]; x <- head(x[order(-x$support), ], 2)
    if (!nrow(x)) NA_character_ else paste(sprintf("%s:%s (%d fragments, %s)", x$chrom, x$pos, as.integer(x$support), x$filter), collapse = "; ") }, "")
  # first-pass call: named viruses seen in batch1_final, then a generic coverage pattern (partial genome at high
  # depth = cloned fragment / lab contaminant; most of the genome thinly covered = real viral DNA in the sample)
  v <- ov$virus
  ov$short_name <- ifelse(grepl("immunodeficiency", v), "lentiviral vector (HIV-1-derived)", ifelse(grepl("murine leukemia|leukemia virus", v, ignore.case = TRUE), "MLV",
                   ifelse(grepl("gammaherpesvirus 4", v), "EBV", ifelse(grepl("betaherpesvirus 5", v), "CMV", v))))
  ov$assessment <- ifelse(grepl("immunodeficiency", v),
      sprintf("likely contaminant: %.0f%% of the genome covered at depth %.0f; a lentiviral vector (HIV-1-derived, used in labs) gives this pattern, infection would cover the whole genome. If reported, call it vector sequence, not HIV", ov$coverage_pct, ov$mean_depth),
    ifelse(grepl("leukemia virus", v, ignore.case = TRUE), "low detection, likely reagent contamination (murine retrovirus; common reagent / mouse-DNA contaminant)",
    ifelse(grepl("gammaherpesvirus 4", v), sprintf("plausible real EBV DNA: %.0f%% of the genome at depth %.1f; latent EBV in lymphocytes of oropharyngeal tissue is common", ov$coverage_pct, ov$mean_depth),
    ifelse(grepl("betaherpesvirus 5", v), sprintf("plausible real CMV DNA (latent, likely blood/immune cells): %.0f%% of the genome at depth %.1f; CMV does not integrate, integration calls are probably artefacts", ov$coverage_pct, ov$mean_depth),
    ifelse(ov$coverage_pct < 30 & ov$mean_depth >= 10, sprintf("review: only %.0f%% of the genome at depth %.0f; partial genome at high depth suggests a cloned fragment / lab contaminant", ov$coverage_pct, ov$mean_depth),
    ifelse(ov$reads < 100, "review: low detection, possibly contamination",
    ifelse(ov$coverage_pct >= 50, sprintf("review: %.0f%% of the genome covered; plausible real viral DNA", ov$coverage_pct),
           "review manually")))))))
  ov$short_note <- ifelse(grepl("immunodeficiency", v), sprintf("high depth on %.0f%% of genome%s; likely lab vector contamination, not infection", ov$coverage_pct,
                                                                ifelse(ov$n_calls_kept == 1, " + single junction", "")),
                   ifelse(grepl("leukemia virus", v, ignore.case = TRUE), "low detection, likely reagent contamination",
                   ifelse(grepl("gammaherpesvirus 4", v), "low coverage across most of genome; plausible latent EBV (common in tonsil lymphocytes)",
                   ifelse(grepl("betaherpesvirus 5", v), "low coverage across most of genome; plausible latent CMV, likely blood/immune cells",
                          sub("^review: ", "needs review: ", ov$assessment)))))
} else {
  ov <- data.frame(sample_id = character(), patient = character(), tissue = character(), virus = character(),
                   short_name = character(), short_note = character(), assessment = character())
}
wcsv(ov[, setdiff(names(ov), c("short_name", "short_note"))], "supplemental/hpv_other_viruses.csv")

# ---- results: per patient (main) ---------------------------------------------------------------------------------
t <- by_sample[by_sample$sample == "tumor", ]; n <- by_sample[by_sample$sample == "normal", ]
bp <- merge(
  data.frame(patient = t$patient, clinical_hpv = t$clinical_hpv, wgs_hpv_category = t$hpv_category, hpv_type = t$hpv_type,
             tumor_copies_per_cell = t$hpv_copies_per_cell, integration_status = t$integration_status,
             n_integrations = t$n_integrations, top_integration_sites = t$top_integration_sites, stringsAsFactors = FALSE),
  data.frame(patient = n$patient, normal_hpv_category = n$hpv_category, normal_hpv_type = n$hpv_type,
             normal_copies_per_cell = n$hpv_copies_per_cell, normal_notes = n$notes, stringsAsFactors = FALSE),
  by = "patient", all = TRUE)
if (any(is.na(bp$clinical_hpv))) bp$clinical_hpv[is.na(bp$clinical_hpv)] <- clin_lab(samples$clinical_hpv[match(bp$patient[is.na(bp$clinical_hpv)], samples$patient)])
bp$wgs_hpv <- ifelse(is.na(bp$wgs_hpv_category), NA, ifelse(bp$wgs_hpv_category %in% c("HPV+ (high)", "HPV+ (low)"), "HPV+", "HPV-"))
bp$agreement <- ifelse(bp$clinical_hpv == "unknown" | is.na(bp$wgs_hpv), "no call",
                ifelse(bp$clinical_hpv == bp$wgs_hpv, "agrees", "DISAGREES"))
if (nrow(ov)) {
  ovs <- ov[order(ov$patient, ov$tissue), ]
  agg <- function(x) paste(x, collapse = "; ")
  o1 <- tapply(sprintf("%s (%s)", ovs$short_name, ovs$tissue), ovs$patient, agg)
  o2 <- tapply(sprintf("%s: %s", ovs$short_name, ovs$short_note), ovs$patient, agg)
  bp$other_viruses <- ifelse(bp$patient %in% names(o1), o1[bp$patient], "none")
  bp$other_virus_notes <- ifelse(bp$patient %in% names(o2), o2[bp$patient], "")
} else { bp$other_viruses <- "none"; bp$other_virus_notes <- "" }
bp <- bp[order(-(bp$wgs_hpv %in% "HPV+"), -ifelse(is.na(bp$tumor_copies_per_cell), -1, bp$tumor_copies_per_cell)), ]
bp <- bp[, c("patient", "clinical_hpv", "wgs_hpv", "agreement", setdiff(names(bp), c("patient", "clinical_hpv", "wgs_hpv", "agreement")))]
wcsv(bp, "main/hpv_by_patient.csv")

cat("samples:", nrow(by_sample), "| patients:", nrow(bp), "| agreement:",
    paste(names(table(bp$agreement)), table(bp$agreement), collapse = ", "), "\n")
cat("integration calls kept:", sum(ia$kept), "of", nrow(ia), "| non-HPV virus detections:", nrow(ov), "\n")
