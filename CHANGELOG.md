# Changelog

All notable changes to this pipeline are documented in this file.
Format based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).

## [Unreleased]

### Added
- `WGS/`: self-contained WGS section (handoff, 2026-12-10). nf-core/sarek 3.9.0 launcher
  (`sarek/run_sarek.sh`, samplesheet checks, Alpine configs as templates rendered per user, MuSE in --tools),
  WGS samplesheet builder, and every downstream module used for batch 1 (post-sarek QC, tumor/normal check,
  coverage QC, 3-caller consensus, MSIsensor-pro, HPV/VIRUSBreakend, TP53 check, figure inputs + figures,
  OncoKB, CHORD, ASCAT refit) with one README runbook. Scripts now require `BATCH=` (no batch-1 default);
  OncoKB picks up coverage_qc / tp53_check output; the HPV results table reads clinical status from the
  master samplesheet; consensus calls find MuSE inside the batch folder.
- `WGS/run_downstream.sh`: submits every downstream module for a finished sarek batch with one command
  (Slurm dependencies, pre-flight checks, `SKIP=` / `DRY_RUN=`). WGS README: download only `WGS/` (sparse checkout
  or tarball). Main README: how to run WGS and circRNA (separate repository) instead of the non-functional
  Nextflow quick start.

### Changed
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
