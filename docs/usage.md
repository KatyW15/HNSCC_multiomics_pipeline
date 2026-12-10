# Usage

## Overview

This pipeline is run in two stages per batch. Stages 1a/1b/1c are unmodified,
pinned, independent nf-core pipeline invocations — not vendored into this
repo — and this pipeline (Stage 2) consumes their output directories.

The Stage 1 launch scripts live in `stage1/`: `stage1/bin/make_stage1_samplesheets.py`
splits the master sample sheet into the three nf-core sample sheets, and
`stage1/run_pipeline.sh` runs one pipeline with the settings in `stage1/conf/` and
`stage1/params/`. See `stage1/README.md`.

## 1. Sample sheet

One row per (patient × tissue × modality). Template: `assets/samplesheet_template.csv`.

Controlled vocabulary (validated at input, not free text):
- `tissue`: `tumor` | `normal`
- `modality`: `rnaseq` (ribo-depleted) | `circrnaseq` (RNase R-treated) | `smrnaseq` | `wgs`
- `hpv_status`: `positive` | `negative` | `unknown`
- `hpv_genotype`: `HPV16` | `HPV18` | `other_highrisk` | `NA`

Missing modalities are expected, not an error — leave `fastq_1`/`fastq_2` blank or
`NA` for a patient/tissue/modality combination that wasn't generated (`sample_id` can
stay filled in), and note why in the `notes` column.

## 2. Stage 1 — nf-core/rnaseq, smrnaseq

WGS (nf-core/sarek and everything after it) is a self-contained section: see [`WGS/README.md`](../WGS/README.md).
Its output folder is what `--sarek_results` below points to.

```bash
# Split the master sheet (wgs -> sarek, rnaseq -> rnaseq, smrnaseq -> smrnaseq;
# circrnaseq rows stay for Stage 2). --patients/--batch subset it for tests.
# sarek's sex column comes from the master sheet's sex column (XX, XY or NA).
python3 stage1/bin/make_stage1_samplesheets.py \
  --master <master samplesheet> \
  --outdir stage1/samplesheets/<run_label>

# Run each pipeline (one at a time for tests)
stage1/run_pipeline.sh rnaseq   stage1/samplesheets/<run_label>/rnaseq_samplesheet.csv   <run_label>
stage1/run_pipeline.sh smrnaseq stage1/samplesheets/<run_label>/smrnaseq_samplesheet.csv <run_label>
```

Pipeline settings (versions, `--tools`, references, STAR chimeric flags) are in
`stage1/params/*.yaml`; Slurm/resource settings in `stage1/conf/*.config`.

- **Stage 1a** — nf-core/rnaseq 3.26.0, `--aligner star_salmon`, strandedness `auto`,
  STAR chimeric output via `--extra_star_align_args`.
- **WGS** — nf-core/sarek 3.9.0, run from `WGS/sarek/run_sarek.sh` (see `WGS/README.md`).
- **Stage 1c** — nf-core/smrnaseq, version pin TBD (open item #19). Single-end: R1 only.

A single command that splits the sheet and launches all three is planned but not
written yet.

## 3. Stage 2 — this pipeline

```bash
nextflow run . \
  -profile slurm \
  --samplesheet <master samplesheet> \
  --rnaseq_results <stage1a_outdir> \
  --sarek_results <stage1b_outdir> \
  --smrnaseq_results <stage1c_outdir> \
  --fasta <hg38 fasta> \
  --gtf <GENCODE v50 gtf> \
  --hpv_panel_fasta <hpv panel fasta> \
  --circrna_annotation <pinned circAtlas hg38 release> \
  --outdir <results dir>
```

### circRNA arm (CIRCRNASEQ)

Requires `--fasta`, `--gtf`, and `--circrna_annotation` (pinned circAtlas hg38
release). Per-aligner indices are built on first run unless supplied via
`--star_index` / `--bwa_index` / `--bowtie2_index` / `--ciriquant_index`
(recommended on the HPC — build once, reuse across batches).

Key knobs (defaults in `nextflow.config`, full list in `nextflow_schema.json`):
- `--circrna_tools circexplorer2,ciriquant,find_circ` — detection ensemble;
  drop entries to disable a caller. Without `ciriquant` the count matrix and
  DESeq2 steps are skipped (it is the uniform quantifier).
- `--circrna_bsj_min_reads 2`, `--circrna_min_tools 2`,
  `--circrna_bsj_merge_slop 5` — consensus/filtering rules.
- `--star_chimeric_args '...'` — must match the Stage 1a nf-core/rnaseq
  `--extra_star_align_args` for the cross-library co-validation to be
  meaningful (see `pipeline_architecture.md` open items #10, #23).

See `pipeline_architecture.md` §3 `CIRCRNASEQ` for the full design and open
items #1, #20–24.

### HPV arm, WGS branch (HPV_DETECTION after sarek)

Runs whenever `--sarek_results` is given: VIRUSBreakend on sarek's
**markduplicates** CRAMs (`<sarek>/csv/markduplicates_no_table.csv`), every
tumor and normal. Needs:

- `--virusbreakend_db` — the prebuilt VIRUSBreakend database folder
  (`virusbreakenddb_20210401`, ~55 GB; download once from
  `https://virusbreakend.s3.us-east-2.amazonaws.com/virusbreakenddb_20210401.tar.gz`
  and keep it off scratch).
- the host reference sarek wrote the CRAMs with: `--wgs_fasta`
  (`Homo_sapiens_assembly38.fasta`, `.fai` + `.dict` beside it) and
  `--wgs_bwa_index` (folder with its bwa index), **or** `--virusbreakend_host_ref`
  pointing at the folder `HPV_PREPARE_HOST_REF` built in an earlier run.
- sarek's `reports/samtools/<id>/<id>.md.cram.stats` and
  `reports/mosdepth/<id>/<id>.md.mosdepth.summary.txt` (written by default).
- the samplesheet's `hpv_status` (clinical, patient level) for the WGS-vs-clinical
  comparison.

HPV-only run (no circRNA references needed):

```bash
nextflow run . -profile slurm \
  --samplesheet <master samplesheet> \
  --sarek_results <stage1b_outdir> \
  --virusbreakend_db <virusbreakenddb_20210401> \
  --wgs_fasta <GATK.GRCh38 Homo_sapiens_assembly38.fasta> \
  --wgs_bwa_index <folder with its bwa index> \
  --skip_circrnaseq \
  --outdir <results dir>
```

Decision rules (defaults from batch1_final, 30/30 patients agree with clinical status):
- `--hpv_min_copies 1.5` / `--hpv_high_copies 5` — HPV copies per cell (viral depth ÷
  half the human depth, not purity-adjusted): `none` | `trace` (< 1.5) |
  `HPV+ (low)` | `HPV+ (high)` (≥ 5). WGS HPV+ = either HPV+ category, called on the tumor.
- `--hpv_int_min_support 5` / `--hpv_int_min_mapq 30` — integration breakpoints kept,
  whatever VIRUSBreakend's FILTER says (its PASS kept 8 of 527 calls). Counts are
  breakpoints, not separate integration sites.

Tumor/normal labels must agree between the samplesheet and sarek's `status`
column; a disagreement stops the run (nothing is relabelled).

## Adding a new batch

Add new rows to the master sample sheet (new `batch_id`) rather than creating
a separate sheet. Re-run all three stages against the cumulative sheet —
Nextflow's `-resume` caching means only new samples and joint/integration
steps actually recompute. See `pipeline_architecture.md` for the rationale.

## Implementation status

- `INPUT_CHECK` — built.
- `HPV_DETECTION` WGS branch (VIRUSBreakend) + `WGS_ADAPTER`'s markduplicates-CRAM
  ingestion — built (2026-12-08), ported from the batch1_final prototype
  (`notes/sarek/hpv_detection/`). Not yet run as Nextflow on Alpine. RNA branches stubbed.
- `CIRCRNASEQ` — subworkflow + module structure built; the bespoke steps
  (`bin/circrna_*.R|py`, `bin/rnaser_efficiency.py`) are scaffolds that exit
  with "not implemented". Runs end to end only under `-stub-run`. Container
  tags and the find_circ mulled image still need pinning
  (`pipeline_architecture.md` §5, open item #22).
- All other subworkflows (§3 of `pipeline_architecture.md`) — stubbed.

See that document's implementation order before expecting a full run to
produce results.
