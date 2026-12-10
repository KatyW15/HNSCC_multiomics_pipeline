# HPV results tables from hpv_detection.sbatch output (VIRUSBreakend on WGS), with the clinical HPV status.
#
#   Rscript hpv_results_table.R hpv=<hpv_detection output> out=<folder> clinical=<master_samplesheet.csv> [min_copies=1.5] [high_copies=5]
#   (key=<sample key xlsx> instead of clinical=: the batch-1 way, reading the sequencing core's sample key)
#
# Writes to out/:
#   hpv_results_by_sample.csv    one row per CRAM: sample info, clinical HPV, WGS HPV category, type, load,
#                                integration status, notes
#   hpv_results_by_patient.csv   one row per patient: clinical vs WGS (tumor) call, type, integrations, normal
#   other_viruses_review.csv     every non-HPV virus VIRUSBreakend reported, with the evidence for manual review
#
# HPV category (copies per cell = viral depth / (human depth / 2), not purity-adjusted), same rule as
# wgs_figures.R: none (no HPV reads) | trace (< min_copies) | HPV+ (low) (min_copies to < high_copies) |
# HPV+ (high) (>= high_copies). Thresholds from batch1_final (2026-12-07): clinical HPV+ tumors 1.84-308 copies,
# clinical HPV- 0-0.99. The same scale is applied to normals; notes explain what a normal's signal likely is.
# Integration status: HPV integration calls kept by hpv_detection.sbatch (hpv_integrations.tsv: >= 5 fragments,
# host MAPQ >= 30, any FILTER). Counts are breakpoints, not separate integration sites.
# Clinical HPV: clinical= master samplesheet (patient_id + hpv_status: positive/negative), or key= the sample key's
# RNA-seq tab (only the patient and HPV columns are read). It is a patient-level status (the tumor's p16/HPV
# test), identical for tumor and normal rows.
suppressPackageStartupMessages({ library(data.table); library(readxl) })

args <- commandArgs(trailingOnly = TRUE)
script_dir <- tryCatch(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))),
                       error = function(e) ".")
opt <- list(hpv = file.path(script_dir, "full_run"), out = file.path(script_dir, "results"),
            key = file.path(script_dir, "../HNSCC Admira master Sample Key_KW_updated20260506.xlsx"),
            clinical = "", min_copies = "1.5", high_copies = "5")
for (a in args) { kv <- regmatches(a, regexpr("=", a), invert = TRUE)[[1]]; opt[[kv[1]]] <- kv[2] }
MINC <- as.numeric(opt$min_copies); HIGHC <- as.numeric(opt$high_copies)
dir.create(opt$out, showWarnings = FALSE, recursive = TRUE)

if (nzchar(opt$clinical)) {
  # clinical HPV per patient from the master samplesheet (one row per sample; hpv_status positive/negative)
  k <- fread(opt$clinical, colClasses = "character")
  if (!all(c("patient_id", "hpv_status") %in% names(k))) stop(opt$clinical, " needs patient_id and hpv_status columns")
  k <- unique(k[, .(patient = patient_id, hpv_raw = tolower(hpv_status))])
  k[, clinical_hpv := fcase(hpv_raw %in% c("positive", "pos", "hpv+"), "HPV+",
                            hpv_raw %in% c("negative", "neg", "hpv-"), "HPV-", default = "unknown")]
} else {
  # clinical HPV per patient (sample key, RNA-seq tab: header on row 4; col 3 = HPV status, col 5 = patient)
  k <- suppressMessages(read_excel(opt$key, sheet = "19118-16Q1-09032024_151120", col_names = FALSE, skip = 4,
                                   .name_repair = "minimal"))
  k <- data.table(patient = as.character(k[[5]]), hpv_raw = as.character(k[[3]]))[grepl("^TP", patient)]
  k[, clinical_hpv := fifelse(startsWith(hpv_raw, "HPV+"), "HPV+", fifelse(grepl("HPV-|p16-", hpv_raw), "HPV-", "unknown"))]
}
clin <- unique(k[, .(patient, clinical_hpv)])
if (anyDuplicated(clin$patient)) stop("patients with conflicting clinical HPV status in the key")

hs <- fread(file.path(opt$hpv, "hpv_summary.tsv"), na.strings = c("NA", ""))
hi_all <- fread(file.path(opt$hpv, "hpv_integrations_all.tsv"))
hi <- fread(file.path(opt$hpv, "hpv_integrations.tsv"))
av <- fread(file.path(opt$hpv, "all_viruses.tsv"))
is_hpv <- function(x) grepl("papilloma", x, ignore.case = TRUE)
short_type <- function(x) fcase(is.na(x), NA_character_, x == "none", "none",
                                grepl("type 16|papillomavirus 16", x, ignore.case = TRUE), "HPV16",
                                grepl("papillomavirus 33", x, ignore.case = TRUE), "HPV33",
                                default = sub(".*papillomavirus (type )?", "HPV", x, ignore.case = TRUE))

# ---- per sample --------------------------------------------------------------------------------------------
s <- merge(hs, clin, by = "patient", all.x = TRUE)
s[is.na(clinical_hpv), clinical_hpv := "unknown"]
s[, copies := as.numeric(hpv_copies_per_genome)]
s[, hpv_category := fcase(qc_status %in% "NO_RESULT" | is.na(copies), NA_character_,
                          hpv_type == "none" | copies == 0, "none", copies >= HIGHC, "HPV+ (high)",
                          copies >= MINC, "HPV+ (low)", default = "trace")]
s[, hpv_type_short := short_type(hpv_type)]

hik <- hi[is_hpv(hpv_type)]
top_sites <- hik[order(-support), .(n_kept = .N,
                  top_sites = paste(head(sprintf("%s:%d (%d fragments)", chrom, pos, support), 3), collapse = "; ")),
                 by = sample_id]
s <- merge(s, top_sites, by = "sample_id", all.x = TRUE)
s[is.na(n_kept), n_kept := 0L]
s[, integration_status := fcase(is.na(hpv_category), NA_character_, n_kept > 0, "integrated",
                                hpv_category %in% c("none", "trace"), "none detected",
                                default = "none detected (episomal or below detection)")]

# tumor/normal comparisons per patient: HPV type, shared integration sites (any call, within 1 kb)
tum <- s[sample == "tumor", .(patient, t_type = hpv_type_short, t_copies = copies)]
s <- merge(s, tum, by = "patient", all.x = TRUE)
hpv_calls <- hi_all[is_hpv(hpv_type) & chrom != "NA", .(patient, sample, chrom, pos = as.numeric(pos), support)]
shared <- merge(hpv_calls[sample == "tumor"], hpv_calls[sample == "normal"], by = c("patient", "chrom"),
                suffixes = c("_t", "_n"), allow.cartesian = TRUE)[abs(pos_t - pos_n) <= 1000]
shared <- shared[, .(shared_site = paste(unique(sprintf("%s:%d", chrom, pos_n)), collapse = "; ")), by = patient]
s <- merge(s, shared, by = "patient", all.x = TRUE)

s[, notes := ""]
add <- function(cond, txt) {   # append txt (one string, or one per row of s) to notes where cond is TRUE
  txt <- rep_len(txt, nrow(s)); i <- which(cond %in% TRUE)
  s[i, notes := fifelse(notes == "", txt[i], paste(notes, txt[i], sep = "; "))]
}
add(s$qc_status %in% "NO_VIRUS", "no virus passed VIRUSBreakend's minimum (50 reads, 10% genome coverage)")
add(s$qc_status %in% "NO_RESULT", "no result: VIRUSBreakend task failed")
add(s$sample == "tumor" & s$hpv_category == "trace" & s$clinical_hpv == "HPV-",
    "trace HPV in a clinically HPV- tumor: likely cross-sample contamination, not HPV-driven")
add(s$sample == "tumor" & s$hpv_category == "HPV+ (low)",
    "low viral load: confirm with RNA E6/E7 or purity-adjusted copies")
add(s$sample == "normal" & !is.na(s$hpv_type_short) & !(s$hpv_type_short %in% "none") &
      !is.na(s$t_type) & s$t_type != "none" & s$hpv_type_short != s$t_type,
    "normal carries a different HPV type than its tumor: cross-sample contamination likely")
add(s$sample == "normal" & !(s$hpv_type_short %in% c("none", NA)) & (is.na(s$t_type) | s$t_type == "none"),
    "HPV in normal but not in tumor: likely contamination")
add(s$sample == "normal" & !is.na(s$shared_site),
    paste0("shares tumor integration site(s) ", s$shared_site, ": tumor cells in the normal sample"))
add(s$sample == "normal" & is.na(s$shared_site) & !(s$hpv_type_short %in% c("none", NA)) &
      s$hpv_type_short == s$t_type & s$t_copies >= MINC,
    sprintf("same HPV type as tumor at %.1f%% of tumor load: tumor cells in normal or contamination",
            100 * s$copies / s$t_copies))
add(s$sample == "normal" & !(s$hpv_type_short %in% c("none", NA)) & s$hpv_type_short == s$t_type &
      s$t_copies < MINC & s$copies > s$t_copies,
    "more HPV in the normal than in its (trace) tumor: source unclear (contamination, or HPV in normal mucosa)")
add(!is.na(s$other_viruses), paste0("other viruses: ", s$other_viruses, " (see other_viruses_review.csv)"))

by_sample <- s[order(patient, -rank(sample)), .(
  patient, sample, sample_id, clinical_hpv, hpv_category, hpv_type = hpv_type_short,
  hpv_reads, hpv_reads_per_million = hpv_rpm, hpv_genome_coverage_pct = coverage_pct,
  hpv_copies_per_cell = copies, human_depth, integration_status, n_integrations = n_kept,
  n_integration_calls_all = n_integrations_all, top_integration_sites = top_sites, notes)]
fwrite(by_sample, file.path(opt$out, "hpv_results_by_sample.csv"))

# ---- per patient (the tumor is what the clinical status describes) ------------------------------------------
t <- by_sample[sample == "tumor"]; n <- by_sample[sample == "normal"]
by_patient <- merge(
  t[, .(patient, clinical_hpv, wgs_hpv_category = hpv_category, hpv_type, tumor_copies_per_cell = hpv_copies_per_cell,
        integration_status, n_integrations, top_integration_sites)],
  n[, .(patient, normal_hpv_category = hpv_category, normal_hpv_type = hpv_type,
        normal_copies_per_cell = hpv_copies_per_cell, normal_notes = notes)], by = "patient", all = TRUE)
by_patient[, wgs_hpv := fcase(is.na(wgs_hpv_category), NA_character_,
                              wgs_hpv_category %in% c("HPV+ (high)", "HPV+ (low)"), "HPV+", default = "HPV-")]
by_patient[, agreement := fcase(clinical_hpv == "unknown" | is.na(wgs_hpv), "no call",
                                clinical_hpv == wgs_hpv, "agrees", default = "DISAGREES")]
setcolorder(by_patient, c("patient", "clinical_hpv", "wgs_hpv", "agreement"))
by_patient <- by_patient[order(-(wgs_hpv == "HPV+"), -tumor_copies_per_cell)]
# written after the non-HPV virus section, which adds the other_viruses columns

# ---- non-HPV viruses, for manual review ----------------------------------------------------------------------
ov <- av[!is_hpv(name_assigned) & !is_hpv(name_genus)]
oi <- hi_all[!is_hpv(hpv_type), .(n_calls_all = .N, n_calls_kept = sum(support >= 5 & suppressWarnings(as.numeric(host_mapq)) >= 30, na.rm = TRUE),
                                  top_call = paste(head(sprintf("%s:%s (%d fragments, %s)", chrom, pos, support, filter)[order(-support)], 2), collapse = "; ")),
             by = .(sample_id, virus = hpv_type)]
ov <- merge(ov[, .(sample_id, patient, tissue, virus = name_assigned, genus = name_genus, reference, reads = numreads,
                   genome_length = endpos, covered_bp = covbases, coverage_pct = coverage, mean_depth = meandepth,
                   mean_mapq = meanmapq, qc_status = QCStatus)],
            oi, by = c("sample_id", "virus"), all.x = TRUE)
for (v in c("n_calls_all", "n_calls_kept")) set(ov, which(is.na(ov[[v]])), v, 0L)
# first-pass assessment (written for batch1_final, 2026-12-08; the numbers are filled in per row). Pattern used:
# partial genome at high depth = a cloned fragment (vector / lab contaminant); whole genome thinly covered =
# genuine viral DNA in the sample
ov[, assessment := fcase(
  grepl("immunodeficiency", virus), sprintf("likely contaminant: %.0f%% of the genome covered at depth %.0f, plus a single integration junction; fits a lentiviral vector (HIV-1-derived, used in labs) rather than infection. If reported, call it vector sequence, not HIV", coverage_pct, mean_depth),
  grepl("leukemia virus", virus), sprintf("likely contaminant: murine retrovirus, %d reads over %.0f%% of the genome; common reagent / mouse-DNA contaminant", reads, coverage_pct),
  grepl("gammaherpesvirus 4", virus), sprintf("plausible real EBV DNA: reads over %.0f%% of the genome at depth %.1f; latent EBV in lymphocytes of oropharyngeal tissue is common", coverage_pct, mean_depth),
  grepl("betaherpesvirus 5", virus), sprintf("plausible real CMV DNA (latent, likely in blood/immune cells): reads over %.0f%% of the genome at depth %.1f; CMV does not integrate, so integration calls are probably artefacts", coverage_pct, mean_depth),
  default = "review")]
fwrite(ov, file.path(opt$out, "other_viruses_review.csv"))

# per-patient summary columns: short virus name (tissue) and a short note, one entry per detection, "; "-joined.
# The HIV-1 hit is named as vector sequence: it is not evidence of patient HIV status
ov[, short_name := fcase(grepl("immunodeficiency", virus), "lentiviral vector (HIV-1-derived)",
                         grepl("leukemia virus", virus), "MLV", grepl("gammaherpesvirus 4", virus), "EBV",
                         grepl("betaherpesvirus 5", virus), "CMV", default = virus)]
ov[, short_note := fcase(
  grepl("immunodeficiency", virus), sprintf("high depth on %.0f%% of genome + single junction; likely lab vector contamination, not infection", coverage_pct),
  grepl("leukemia virus", virus), "low detection, likely reagent contamination",
  grepl("gammaherpesvirus 4", virus), "low coverage across most of genome; plausible latent EBV (common in tonsil lymphocytes)",
  grepl("betaherpesvirus 5", virus), "low coverage across most of genome; plausible latent CMV, likely blood/immune cells",
  default = "not reviewed")]
ovp <- ov[order(patient, tissue), .(other_viruses = paste(sprintf("%s (%s)", short_name, tissue), collapse = "; "),
                                    other_virus_notes = paste(sprintf("%s: %s", short_name, short_note), collapse = "; ")),
          by = patient]
by_patient <- merge(by_patient, ovp, by = "patient", all.x = TRUE, sort = FALSE)
by_patient[is.na(other_viruses), `:=`(other_viruses = "none", other_virus_notes = "")]
by_patient <- by_patient[order(-(wgs_hpv == "HPV+"), -tumor_copies_per_cell)]
fwrite(by_patient, file.path(opt$out, "hpv_results_by_patient.csv"))

cat("written to", normalizePath(opt$out), "\n")
cat("patients:", nrow(by_patient), "| agreement:", paste(names(table(by_patient$agreement)), table(by_patient$agreement), collapse = ", "), "\n")
print(table(sample = by_sample$sample, category = by_sample$hpv_category, useNA = "ifany"))
cat("non-HPV virus detections:", nrow(ov), "\n")
