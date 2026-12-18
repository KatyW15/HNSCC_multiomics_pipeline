# Changelog

All notable changes to this pipeline are documented in this file.
Format based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).

## [Unreleased]

### Added
- `WGS/wgs_report/germline_table.R` + `WGS/wgs_report/panels/`: builds report table S03 from the germline_extract
  bundle - panel membership (ACMG SF v3.2; PanelApp "Adult solid tumours cancer susceptibility" v2.40 green genes;
  the HNSCC driver and circRNA biogenesis lists), ClinVar P/LP or rare predicted-LoF filter, tumor allele depth at
  each site, and flags for tumor support, cohort recurrence, common gnomAD alleles and implausible normal VAF.
  `build_report.R germline=<bundle>` fills S03 and the summary's germline column from it.
- `WGS/germline/germline_extract.sbatch` added to the package (it was only in the working notes).
- `WGS/tp53_check/annotate_low_support.py`: fills the consequence / protein change of low-support calls from
  Ensembl's VEP REST API (coordinates only, no IDs), so the oncoprint can colour them by mutation class. Runs
  locally - Alpine cannot reach EBI.
- `wgs_figures.R` figure `04_oncoplot_circrna_biogenesis`: an oncoprint of the curated circRNA biogenesis gene
  list (new `biogenesis=` option, default `docs/circrna_biogenesis_genes.csv`), every gene shown whether altered or
  not, with a strip for each gene's role in biogenesis. Table: `tables/circrna_biogenesis_alterations.tsv`. The
  biogenesis genes were added to `coverage_qc/always_genes.txt` so the next coverage run lets the figure hatch them.
- Report tables S26 `driver_gene_list` and S27 `circrna_biogenesis_gene_list`: the two curated gene lists the
  figures and the summary columns are built from, shipped with the report.
- `wgs_figures.R` figure 02 `02_oncoplot_top_oncogenic`: an oncoprint of every gene with an OncoKB oncogenic or
  likely oncogenic mutation, whether or not it is on the HNSCC driver list, with a row annotation marking which
  genes figure 01 already shows. The previous figure 02 (top mutated genes, no driver filter) is now `02b`.
- Report table S15 `other_viruses_review`: the non-HPV viruses VIRUSBreakend reported, with the evidence and an
  assessment of each (lab vector or reagent contaminant vs real viral DNA). The per-patient HPV table now points at
  S15 instead of a file name. With S26/S27 the supporting tables are S01-S27.
- `WGS/`: self-contained WGS section (handoff, 2026-12-10). nf-core/sarek 3.9.0 launcher
  (`sarek/run_sarek.sh`, samplesheet checks, Alpine configs as templates rendered per user, MuSE in --tools),
  WGS samplesheet builder, and every downstream module used for batch 1 (post-sarek QC, tumor/normal check,
  coverage QC, 3-caller consensus, MSIsensor-pro, HPV/VIRUSBreakend, TP53 check, figure inputs + figures,
  OncoKB, CHORD, ASCAT refit) with one README runbook. Scripts now require `BATCH=` (no batch-1 default);
  OncoKB picks up coverage_qc / tp53_check output; the HPV results table reads clinical status from the
  master samplesheet; consensus calls find MuSE inside the batch folder.
- `WGS/collect_results.sh`: gathers each module's headline table (tables/main), supporting tables
  (tables/supplemental), reports and per-tumor variant files into `<batch>/results/` with a MANIFEST, and one
  download. WGS README: new "Outputs" section (batch folder layout, results folder, what stays apart). QC thresholds
  approved (2026-12-11); oncoprint redrawn with ComplexHeatmap (okabe/wine palette, hatched not-assessable cells,
  TMB order, captions); wgs_figures.R options only=, onco_order=, onco_palette=, onco_hpv=.
- `WGS/run_downstream.sh`: submits every downstream module for a finished sarek batch with one command
  (Slurm dependencies, pre-flight checks, `SKIP=` / `DRY_RUN=`). WGS README: download only `WGS/` (sparse checkout
  or tarball). Main README: how to run WGS and circRNA (separate repository) instead of the non-functional
  Nextflow quick start.

### Changed
- HNSCC driver list verified and extended (2026-12-18): checked against the TCGA HNSC significantly mutated genes
  (MutSigCV 2CV, q <= 0.1, Broad GDAC run behind Nature 2015;517:576-82) and OncoKB's curated gene list. 38 of the
  41 genes are OncoKB-curated with no role disagreement; the 9 TCGA-significant, OncoKB-curated genes that were
  missing are added (ARID2, ASXL1, CTCF, KDM6A, MAPK1, PIK3R1, RASA1, RHOA, SMAD4), making 50. Tiers are no longer
  used for the oncoprint's row order (rows are ordered by the number of altered tumors).
- Low-support mutations in the driver oncoprint are now drawn in their own mutation class's colour, as a smaller
  bordered box in a paler shade, instead of one flat light blue (`onco_palette=maftools` keeps the old mark).
- Figures renumbered a second time (2026-12-16): the circRNA biogenesis oncoprint takes number 04 and the figures
  after it move up one (TCGA comparison 05 ... HPV integration map 21; clonality 22-23). Main figure 2 now comes
  from `14_cn_heatmap_clustered`. `02b` (top mutated genes) is the only figure that keeps a letter.
- The report write-up is also written as a Word document (`<batch>_WGS_report.docx`), by the new
  `WGS/wgs_report/md_to_docx.py` - python3 only, no pandoc, node or extra packages, so it works on Alpine too.
- S05 (OncoKB annotations) folded into S01: the coding variant table now carries every OncoKB field
  (oncogenicity, mutation effect, therapeutic/diagnostic/prognostic levels, curated gene/variant, driver evidence,
  de-identified query id), and the supporting tables are renumbered S01-S24 with no gap.
- Supporting tables revised after review (2026-12-16, numbers as renumbered): S04 driver status spells out each
  mutation as its protein change (non-coding ones named: splice site, promoter) instead of "mut", and lists
  `genes_low_coverage` / `genes_low_support` instead of counting them; S17 (MSI) gained `msi_status` (MSS, or MSI-H
  at >= 10% unstable sites as a guard - no validated WGS cutoff exists); the S01, S15 (signature refit) and S16
  (tobacco/APOBEC indicators) descriptions now say what each table holds. `oncokb_drivers_by_patient.tsv` itself is
  unchanged, since the figures read it.
- Driver genes too poorly covered to call a mutation are labelled "low coverage" (was "not assessable"; column
  `n_driver_genes_low_coverage`), and the rule is now < 50% of coding bases callable (tumor >= 10x, normal >= 6x)
  with no driver mutation found, instead of detection power < 0.5 (`callable_min=`). OncoKB's TSG-truncation rule
  now needs VEP and OncoKB to agree on the gene (a nonsense variant in a gene nested in an RB1 intron was counted
  as an RB1 driver). Report summary table columns revised.
- Figure set revised after review (2026-12-15): 04 (DBS/ID profiles), 07b (purity/ploidy), 14 (HPV reads) and the
  12c forest plot removed; 03b split into counts (`03b`) and fractions (`03c`); 09 reduced to SVs per tumor; 13 gained
  HPV16/HPV33 ORF schematics on the real reference coordinates; explanatory captions on 04b, 06, 09, 12 and 13;
  per-patient rainfall and circos PNGs moved to subfolders. New options `sig_label_min=` and `chrom_axis(chroms)`.
  Bug fix: the ID3 tobacco indicator matched no rows of the ID83 matrix (`^1_C_deletion` vs `C_deletion_<n>`), so it
  was 0 for every tumor; figure 12 no longer draws LOH/ploidy panels when too few ASCAT fits are plausible.
- Figures renumbered 01-22 with no letter suffixes (second review, 2026-12-15); the delivered set for batch 1 is
  01-20, with 21-22 (clonality) last because they need an ASCAT fit. `only=` names follow the new numbers.
  The top-mutated-genes figure (02) is drawn with ComplexHeatmap instead of `maftools::oncoplot`, so it carries the
  same palette, "% altered" bar and low-coverage hatching as the driver oncoprint; its NOTCH1 caveat moved from the
  title to the caption. `coverage_qc/always_genes.txt` (new) adds that figure's 21 non-driver genes to the coding-depth
  profile, with their CDS appended to `target_cds_gencode_v46.bed`, so a future run can hatch all of them.
- Figure 09 (tobacco): the SBS4 panel was replaced by the C>A fraction of SNVs counted from the SBS96 matrix, so none
  of the three tobacco marks depends on the COSMIC refit; SBS4 stays in `tables/tobacco_indicators.tsv`.
- Kataegis foci are now scored for the APOBEC TpCpW motif (`frac_CtoT_CtoG`, `frac_TCW`, `apobec_type` in
  `tables/kataegis_foci.tsv`), and figure 11 gained a panel counting APOBEC-type foci per tumor.
- WGS no longer runs from `stage1/` (`conf/sarek.config`, `params/sarek.yaml` removed; `run_pipeline.sh sarek`
  points to `WGS/`). README organized by data type instead of stages.

### Added (earlier)
- Initial repository scaffold: directory structure, config skeletons, CI skeleton.
- Reference bundle download script (hg38 GENCODE Release 50, 8-genotype HPV panel).
- `CIRCRNASEQ` subworkflow built out (structure + module/bin scaffolds): shared
  chimeric-aware STAR pass; CIRCexplorer2 + CIRIquant + find_circ detection
  ensemble (`--circrna_tools` toggle); `PREPARE_GENOME` index/annotation builds;
  cross-tool consensus (`--circrna_min_tools`, `--circrna_bsj_merge_slop`);
  circAtlas known/novel annotation; CIRIquant count matrix; paired DESeq2;
  cross-library co-validation vs total RNA-seq chimeric junctions; RNase R
  efficiency QC. Bespoke `bin/circrna_*.R|py` steps are scaffolds
  (`-stub-run` only). Container tags and the find_circ mulled image are not yet
  pinned. See `pipeline_architecture.md` §3 + open items #1, #20–24.
- `stage1/`: launch scaffolding for the three Stage 1 nf-core pipelines (sarek,
  rnaseq, smrnaseq). `bin/make_stage1_samplesheets.py` splits the master sample
  sheet into the three nf-core sample sheets; `run_pipeline.sh` runs one pipeline
  with shared Alpine settings (`conf/alpine.config`, `env/alpine_env.sh`) plus
  per-pipeline overrides (`conf/*.config`) and parameters (`params/*.yaml`).
  Values still to fill in are marked TODO; the all-in-one launcher is not
  written yet.
- `--smrnaseq_results` param (Stage 1c nf-core/smrnaseq output dir).
- `HPV_DETECTION` WGS branch, run after sarek when `--sarek_results` is given:
  `HPV_PREPARE_HOST_REF` → `VIRUSBREAKEND` (per tumor and normal markduplicates
  CRAM) → `HPV_WGS_TABLES` (`bin/hpv_virusbreakend_sample.sh`,
  `bin/hpv_prepare_host_ref.sh`, `bin/hpv_wgs_tables.R`). Ported from the
  batch1_final prototype; decision rules `--hpv_min_copies 1.5`,
  `--hpv_high_copies 5`, `--hpv_int_min_support 5`, `--hpv_int_min_mapq 30`.
  Writes `tables/main/hpv_by_patient.csv` and
  `tables/supplemental/hpv_by_sample.csv`, `hpv_other_viruses.csv`.
- `WGS_ADAPTER`: emits sarek's markduplicates CRAMs (+ samtools stats, mosdepth
  summary); stops on a tumor/normal disagreement between the samplesheet and sarek.
- `--skip_circrnaseq` to run the other arms without the circRNA references.
- Results convention: `tables/main/` (one headline table per module) and
  `tables/supplemental/`.

### Changed
- `make_stage1_samplesheets.py`: the sarek sheet's `sex` column comes from the
  master sheet's `sex` column; `--sex-lookup` now only fills blanks, and a
  master/lookup disagreement is an error.
- smRNA-seq moved to Stage 1 (nf-core/smrnaseq): `SMRNASEQ` stub replaced by
  `SMRNASEQ_ADAPTER`, which ingests the Stage 1c output instead of running its
  own alignment/miRDeep2, matching `WGS_ADAPTER` / `RNASEQ_ADAPTER`.
- `INPUT_CHECK` treats `NA` like blank in `sample_id`/`fastq_1`/`fastq_2`, and a
  row is "missing" when `fastq_1` is blank/NA (its `sample_id` may stay filled
  in), so the master sample sheet's documented missing rows pass validation.
- `conf/slurm.config`: QoS `normal` -> `cpu-normal` (Alpine's QoS name);
  `process_high` runs on `cpu-long`; submit rate matches Stage 1.

Nothing tagged yet — no released version exists.
