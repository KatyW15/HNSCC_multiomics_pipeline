# Shared readers for the figure-inputs bundle (made by figure_inputs.sbatch). Sourced by wgs_figures.R and by the
# later steps that read the same bundle (oncokb/oncokb_prep.R, the report builder), so every step sees the same
# variants, consequences and copy-number states.
#
#   source("wgs_common.R")
#   V   <- read_snvs(IN, pairs, CHROMS)          # consensus SNV/MNV/indels, one row each, most severe VEP consequence
#   MAF <- to_maf(V)                             # MAF columns (maftools / OncoKB allele convention)
#   CN  <- read_cn(IN, pairs, CHROMS, cn_mode, amp_ratio, max_homdel_mb)   # segments + purity/ploidy (pairs$sex: male chrX)
#   GC  <- gene_coords_hg38(CHROMS)              # gene symbol -> hg38 coordinates
#   gene_cn(CN$seg, GC)                          # gene-level amp / homdel
# Needs data.table; gene_coords_hg38() also needs TxDb.Hsapiens.UCSC.hg38.knownGene and org.Hs.eg.db.

if (!exists("msg")) msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")

# ---------------------------------------------------------------- gene coordinates (hg38, Entrez genes)
gene_coords_hg38 <- function(chroms = CHROMS) {  # one row per gene symbol: gene, chrom, start, end (Entrez genes)
  suppressPackageStartupMessages({ library(TxDb.Hsapiens.UCSC.hg38.knownGene); library(org.Hs.eg.db) })
  txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
  GenomeInfoDb::seqlevels(txdb) <- chroms   # drop alt/fix contigs first, or genes with patch copies (HRAS, HLA) are lost
  g <- suppressMessages(GenomicFeatures::genes(txdb, single.strand.genes.only = TRUE))
  sym <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, g$gene_id, "SYMBOL", "ENTREZID"))
  dt <- data.table(gene = unname(sym), chrom = as.character(GenomicRanges::seqnames(g)),
                   start = GenomicRanges::start(g), end = GenomicRanges::end(g))
  unique(dt[!is.na(gene)], by = "gene")
}

SO_RANK <- c("transcript_ablation", "splice_acceptor_variant", "splice_donor_variant", "stop_gained", "frameshift_variant",
  "stop_lost", "start_lost", "transcript_amplification", "feature_elongation", "feature_truncation", "inframe_insertion",
  "inframe_deletion", "missense_variant", "protein_altering_variant", "splice_donor_5th_base_variant",
  "splice_region_variant", "splice_donor_region_variant", "splice_polypyrimidine_tract_variant",
  "incomplete_terminal_codon_variant", "start_retained_variant", "stop_retained_variant", "synonymous_variant",
  "coding_sequence_variant", "mature_miRNA_variant", "5_prime_UTR_variant", "3_prime_UTR_variant",
  "non_coding_transcript_exon_variant", "intron_variant", "NMD_transcript_variant", "non_coding_transcript_variant",
  "coding_transcript_variant", "upstream_gene_variant", "downstream_gene_variant", "TFBS_ablation",
  "TFBS_amplification", "TF_binding_site_variant", "regulatory_region_ablation", "regulatory_region_amplification",
  "regulatory_region_variant", "intergenic_variant", "sequence_variant")
NONSYN <- c("Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Translation_Start_Site", "Nonsense_Mutation",
            "Nonstop_Mutation", "In_Frame_Del", "In_Frame_Ins", "Missense_Mutation")
AA3 <- c(Ala = "A", Arg = "R", Asn = "N", Asp = "D", Cys = "C", Gln = "Q", Glu = "E", Gly = "G", His = "H", Ile = "I",
         Leu = "L", Lys = "K", Met = "M", Phe = "F", Pro = "P", Ser = "S", Thr = "T", Trp = "W", Tyr = "Y", Val = "V",
         Ter = "*", Sec = "U", Xaa = "X")
short_hgvsp <- function(x) {
  x <- sub("^[^:]*:", "", x); x <- gsub("%3D", "=", x, fixed = TRUE)
  for (k in names(AA3)) x <- gsub(k, AA3[[k]], x, fixed = TRUE)
  x[x == ""] <- NA; x
}
vep_to_maf_class <- function(cons, vtype, ref, alt) {  # vcf2maf's mapping, most severe term first
  inframe <- abs(nchar(ref) - nchar(alt)) %% 3 == 0
  fcase(
    grepl("^(splice_acceptor|splice_donor|transcript_ablation|exon_loss)", cons), "Splice_Site",
    cons == "stop_gained", "Nonsense_Mutation",
    cons == "frameshift_variant" | (cons == "protein_altering_variant" & !inframe),
      ifelse(vtype == "DEL", "Frame_Shift_Del", "Frame_Shift_Ins"),
    cons == "stop_lost", "Nonstop_Mutation",
    cons == "start_lost", "Translation_Start_Site",
    cons == "inframe_insertion" | (cons == "protein_altering_variant" & inframe & vtype == "INS"), "In_Frame_Ins",
    cons == "inframe_deletion" | (cons == "protein_altering_variant" & inframe & vtype == "DEL"), "In_Frame_Del",
    cons %in% c("missense_variant", "coding_sequence_variant", "protein_altering_variant"), "Missense_Mutation",
    cons %in% c("transcript_amplification", "intron_variant"), "Intron",
    grepl("^splice_", cons), "Splice_Region",
    cons %in% c("incomplete_terminal_codon_variant", "synonymous_variant", "stop_retained_variant",
                "start_retained_variant", "NMD_transcript_variant"), "Silent",
    cons %in% c("mature_miRNA_variant", "non_coding_transcript_exon_variant", "non_coding_transcript_variant"), "RNA",
    cons == "5_prime_UTR_variant", "5'UTR",
    cons == "3_prime_UTR_variant", "3'UTR",
    cons == "upstream_gene_variant", "5'Flank",
    cons == "downstream_gene_variant", "3'Flank",
    default = "IGR")
}

read_snvs <- function(IN, pairs, CHROMS) {  # pairs: pair, patient, tumor, normal
  csq_fields <- readLines(file.path(IN, "csq_format.txt"))
  out <- list()
  for (i in seq_len(nrow(pairs))) {
    P <- pairs$pair[i]; f <- file.path(IN, "snv", paste0(P, ".tsv"))
    if (!file.exists(f) || file.size(f) == 0) { msg(P, ": no SNV table"); next }
    d <- fread(f, header = FALSE, sep = "\t", colClasses = "character", fill = TRUE)
    s <- names(d)[-(1:5)]
    nm <- sapply(s, function(cn) sub("=.*", "", d[[cn]][1]))
    tcol <- s[endsWith(nm, pairs$tumor[i])]; ncol <- s[endsWith(nm, pairs$normal[i])]
    if (length(tcol) != 1 || length(ncol) != 1) stop(P, ": cannot tell tumor/normal sample apart in ", paste(nm, collapse = ", "))
    tad <- tstrsplit(sub(".*=", "", d[[tcol]]), ",", fixed = TRUE)
    nad <- tstrsplit(sub(".*=", "", d[[ncol]]), ",", fixed = TRUE)
    out[[P]] <- data.table(patient = pairs$patient[i], chrom = d$V1, pos = as.integer(d$V2), ref = d$V3,
                           alt = sub(",.*", "", d$V4),   # multiallelic: first ALT (rare among PASS calls)
                           csq = d$V5, t_ref = as.integer(tad[[1]]), t_alt = as.integer(tad[[2]]),
                           n_ref = as.integer(nad[[1]]), n_alt = as.integer(nad[[2]]))
  }
  v <- rbindlist(out)
  v <- v[chrom %in% CHROMS]
  v[, vid := .I]
  v[, vtype := fcase(nchar(ref) == nchar(alt) & nchar(ref) == 1, "SNP", nchar(ref) == nchar(alt) & nchar(ref) == 2, "DNP",
                     nchar(ref) == nchar(alt) & nchar(ref) == 3, "TNP", nchar(ref) == nchar(alt), "ONP",
                     nchar(alt) > nchar(ref), "INS", default = "DEL")]
  v[, vaf := t_alt / (t_ref + t_alt)]

  # VEP: one CSQ entry per gene (--per_gene); keep the most severe, canonical first
  need <- c("Consequence", "SYMBOL", "CANONICAL", "HGVSp", "BIOTYPE", "Protein_position", "Amino_acids")
  if (any(!need %in% csq_fields)) stop("VEP CSQ lacks ", paste(setdiff(need, csq_fields), collapse = ", "), " (csq_format.txt)")
  e <- v[, .(entry = unlist(strsplit(csq, ",", fixed = TRUE))), by = vid]
  parts <- tstrsplit(paste0(e$entry, "|END"), "|", fixed = TRUE, keep = match(need, csq_fields))  # |END keeps trailing empty fields
  e[, (need) := parts]
  e[, cons1 := vapply(strsplit(Consequence, "&", fixed = TRUE), function(t) t[which.min(match(t, SO_RANK, nomatch = 99))], "")]
  e[, rank := match(cons1, SO_RANK, nomatch = 99)]
  e[, `:=`(canon = CANONICAL %in% "YES", pc = BIOTYPE %in% "protein_coding")]
  setorder(e, vid, rank, -canon, -pc)
  e <- e[!duplicated(vid)]
  v <- merge(v, e[, .(vid, cons1, SYMBOL, HGVSp, Protein_position, Amino_acids)], by = "vid", all.x = TRUE)
  v[, csq := NULL]
  v[, Variant_Classification := vep_to_maf_class(cons1, vtype, ref, alt)]
  # VEP leaves HGVSp empty when it runs without the reference FASTA; rebuild a short protein change from
  # Protein_position + Amino_acids (p.R248Q, p.C1040*, p.P123fs, p.L45=, p.K10del-style approximations)
  nohg <- (is.na(v$HGVSp) | v$HGVSp == "") & !is.na(v$Protein_position) & grepl("^[0-9]", v$Protein_position)
  if (any(nohg)) {
    if (all(is.na(v$HGVSp) | v$HGVSp == "")) msg("VEP HGVSp is empty; protein changes rebuilt from Protein_position + Amino_acids")
    pos1 <- sub("[-/].*", "", v$Protein_position[nohg])
    aa <- tstrsplit(v$Amino_acids[nohg], "/", fixed = TRUE, fill = "")
    aa_ref1 <- substr(aa[[1]], 1, 1); aa_alt <- aa[[2]]   # not "alt": that is a column of v
    aa_cls <- v$Variant_Classification[nohg]; aa_pos <- pos1; aa_ref <- aa[[1]]
    hg <- fcase(grepl("Frame_Shift", aa_cls), paste0("p.", aa_ref1, aa_pos, "fs"),
                aa_cls == "In_Frame_Del", paste0("p.", aa_ref1, aa_pos, "del"),
                aa_cls == "In_Frame_Ins", paste0("p.", aa_ref1, aa_pos, "ins"),
                aa_alt == "", paste0("p.", aa_ref1, aa_pos, "="),
                default = paste0("p.", aa_ref, aa_pos, gsub("-", "", aa_alt)))
    v[nohg, HGVSp := hg]
  }
  v[, c("Protein_position", "Amino_acids") := NULL]
  v[is.na(SYMBOL) | SYMBOL == "", Variant_Classification := "IGR"]
  v[]
}

to_maf <- function(v) {  # MAF allele convention: indels drop the shared anchor base, "-" for the empty allele
  m <- v[, .(vid, Hugo_Symbol = fifelse(is.na(SYMBOL) | SYMBOL == "", "Unknown", SYMBOL), Chromosome = chrom,
             Start_Position = pos, End_Position = pos + nchar(ref) - 1L, Reference_Allele = ref, Tumor_Seq_Allele2 = alt,
             Variant_Classification, Variant_Type = vtype, Tumor_Sample_Barcode = patient,
             HGVSp_Short = short_hgvsp(HGVSp), t_ref_count = t_ref, t_alt_count = t_alt, vaf)]
  anch <- m$Variant_Type %in% c("INS", "DEL") & substr(m$Reference_Allele, 1, 1) == substr(m$Tumor_Seq_Allele2, 1, 1)
  m[anch & Variant_Type == "DEL", `:=`(Start_Position = Start_Position + 1L,
                                       Reference_Allele = substring(Reference_Allele, 2), Tumor_Seq_Allele2 = "-")]
  m[anch & Variant_Type == "INS", `:=`(End_Position = Start_Position + 1L, Reference_Allele = "-",
                                       Tumor_Seq_Allele2 = substring(Tumor_Seq_Allele2, 2))]
  m[]
}

# ---------------------------------------------------------------- copy number
PAR_HG38 <- c(2781479, 155701383)   # chrX PAR1 end / PAR2 start (hg38)
read_cn <- function(IN, pairs, CHROMS, cn_mode = "auto", AMP_RATIO = 2, MAX_HOMDEL_MB = 20) {
  # list(seg = segments with state amp/gain/neutral/loss/homdel, pp = purity/ploidy and the CN source per patient)
  # pairs needs pair, patient; a sex column (XX/XY) is used to correct CNVkit's male chrX
  segs <- list(); pp <- list()
  for (i in seq_len(nrow(pairs))) {
    P <- pairs$pair[i]; pt <- pairs$patient[i]
    fpp <- file.path(IN, "ascat", paste0(P, ".purityploidy.txt"))
    fsg <- file.path(IN, "ascat", paste0(P, ".segments.txt"))
    fcn <- file.path(IN, "cnvkit", paste0(P, ".cns"))
    purity <- NA_real_; ploidy <- NA_real_
    if (file.exists(fpp)) { x <- fread(fpp); purity <- x$AberrantCellFraction[1]; ploidy <- x$Ploidy[1] }
    homdel_mb <- NA_real_
    s <- if (file.exists(fsg)) tryCatch(fread(fsg), error = function(e) data.table()) else data.table()
    if (nrow(s)) {
      homdel_mb <- s[nMajor + nMinor == 0, sum(endpos - startpos + 1)] / 1e6
    }
    ascat_status <- if (is.na(purity) || is.na(homdel_mb) || purity <= 0) "failed" else if (purity >= 0.99) "no fit (purity 1)" else
      if (homdel_mb > MAX_HOMDEL_MB) sprintf("implausible (%.0f Mb homdel)", homdel_mb) else "fit"
    ascat_ok <- ascat_status == "fit" && cn_mode != "cnvkit"
    if (ascat_ok) {
      s <- s[, .(patient = pt, chrom = ifelse(grepl("^chr", chr), chr, paste0("chr", chr)), start = startpos,
                 end = endpos, nMajor, nMinor, total = nMajor + nMinor)]
      base <- max(1, round(ploidy))
      s[, `:=`(log2r = log2(pmax(total, 0.05) / ploidy),
               state = fcase(total == 0, "homdel", total >= AMP_RATIO * ploidy, "amp", total > base, "gain",
                             total < base, "loss", default = "neutral"),
               loh = nMinor == 0 & total > 0, source = "ASCAT")]
    } else if (file.exists(fcn)) {
      s <- fread(fcn)
      s <- s[, .(patient = pt, chrom = chromosome, start, end, nMajor = NA_integer_, nMinor = NA_integer_,
                 total = NA_real_, log2r = log2)]
      # CNVkit log2 is relative to a 2-copy reference, so a male X (one copy) sits near -1 and noise pushes it past
      # the homdel cutoff (tnfix: ~270 false X-linked "homdels" in men). Shift male X by +1 (CNVkit's own male
      # convention), outside the pseudoautosomal regions, which are 2-copy in men.
      sx <- if ("sex" %in% names(pairs)) as.character(pairs$sex[i]) else NA_character_
      if (sx %in% c("XY", "M", "male")) {
        par <- s$chrom == "chrX" & ((s$start + s$end) / 2 <= PAR_HG38[1] | (s$start + s$end) / 2 >= PAR_HG38[2])
        s[chrom == "chrX" & !par, log2r := log2r + 1]
      } else if (!sx %in% c("XX", "F", "female")) msg(pt, ": sex unknown, CNVkit chrX left unadjusted")
      s[, `:=`(state = fcase(log2r <= -1.5, "homdel", log2r >= 1, "amp", log2r > 0.2, "gain", log2r < -0.2, "loss",
                             default = "neutral"), loh = NA, source = "CNVkit")]
    } else { msg(P, ": no copy number"); next }
    segs[[P]] <- s[chrom %in% CHROMS]
    pp[[P]] <- data.table(patient = pt, purity, ploidy, homdel_mb, ascat_status, cn_source = s$source[1])
  }
  list(seg = rbindlist(segs), pp = rbindlist(pp))
}

# gene-level copy number: amp / homdel only (the events that matter for drivers and that OncoKB curates).
# A gene touching any homdel segment is homdel; otherwise any amp segment makes it amp.
gene_cn <- function(seg, coords, genes = NULL) {
  g <- if (is.null(genes)) copy(coords) else coords[gene %in% genes]
  setkey(g, chrom, start, end)
  s <- copy(seg); setkey(s, chrom, start, end)
  o <- foverlaps(g, s, nomatch = NULL)
  o <- o[, .(state = if (any(state == "homdel")) "homdel" else if (any(state == "amp")) "amp" else "none"),
         by = .(patient, gene)]
  o[state != "none"]
}

# ---------------------------------------------------------------- driver-gene detectability (coverage_qc)
read_detectability <- function(path, callable_min = 50) {
  # coverage_qc cds_pair_gene.tsv (or its folder) -> patient, gene, power, pct_callable, tumor_mean, assessable.
  # A gene is assessable in a tumor when >= callable_min % of its coding bases are callable (tumor >= 10x and
  # normal >= 6x, coverage_qc defaults; the thresholds are read from the column name). Rule chosen by the user
  # 2026-12-15 over detection power (simpler to explain; same verdict for 97.5% of batch-1 gene x tumor cells).
  # Detection power is still returned for reference. Missing pairs/genes count as assessable.
  f <- if (dir.exists(path)) file.path(path, "cds_pair_gene.tsv") else path
  if (!file.exists(f)) stop("coverage table not found: ", f, " (coverage_qc cds_pair_gene.tsv)")
  d <- fread(f, sep = "\t")
  pcol <- grep("^detection_power", names(d), value = TRUE)[1]
  ccol <- grep("^pct_callable", names(d), value = TRUE)[1]
  if (is.na(ccol)) stop(f, " has no pct_callable column (older coverage_qc version?)")
  d <- d[, .(patient = as.character(patient), gene = as.character(gene),
             power = if (is.na(pcol)) NA_real_ else suppressWarnings(as.numeric(get(pcol))),
             pct_callable = suppressWarnings(as.numeric(get(ccol))),
             tumor_mean = suppressWarnings(as.numeric(tumor_mean)))]
  d[, assessable := is.na(pct_callable) | pct_callable >= callable_min]
  # depth thresholds behind pct_callable_T<x>x_N<y>x, for figure captions
  attr(d, "tumor_min") <- suppressWarnings(as.integer(sub(".*_T([0-9]+)x.*", "\\1", ccol)))
  attr(d, "normal_min") <- suppressWarnings(as.integer(sub(".*_N([0-9]+)x.*", "\\1", ccol)))
  attr(d, "callable_min") <- callable_min
  d[]
}
