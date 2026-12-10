# HNSCC_multiomics_pipeline

Nextflow (DSL2) pipeline for multi-omics profiling of paired tumor/normal HNSCC samples
(RNA-seq, circRNA-seq, smRNA-seq, WGS), with an emphasis on circRNA biomarker discovery
and HPV-status-stratified analysis. Built for reproducible, incremental batch processing
as new patient cohorts are collected.

Pipeline is designed to run on Alpine (CU's SLURM controlled HPC).

Current status: 

    12/10/2026 
    WGS pipeline has been designed, tested, and is ready for use. 
    CircRNA pipeline is partially complete. It runs ciri2 and ciriQuant but does not yet have 2 additional circRNA detection tools built in as planned. 
    Total RNA-seq and smRNA-seq have placeholders for planned nf-core pipelines, untested.

## Sections

| Data type | Where | Status |
|---|---|---|
| **WGS** (tumor/normal) | [`WGS/`](WGS/README.md) | **Ready to run.** nf-core/sarek + downstream modules (QC, consensus calls, MSI, HPV, OncoKB, HRD, figures). Used for batch 1 (30 pairs, Dec 2026). Self-contained: start at `WGS/README.md`. |
| Total RNA-seq, smRNA-seq | [`stage1/`](stage1/README.md) | nf-core/rnaseq and smrnaseq launch scripts; in development |
| circRNA-seq, HPV (Nextflow port), cross-omics integration | `main.nf`, `workflows/`, `subworkflows/`, `modules/` | Nextflow pipeline; in development, not yet run end to end |

The Nextflow pipeline consumes the WGS and RNA output folders as input parameters
(`--sarek_results` = a WGS batch's sarek output folder).

## Requirements

- Nextflow (DSL2)
- Singularity/Apptainer
- Slurm (see `conf/slurm.config`)

## Quick start (Nextflow pipeline, in development)

For WGS, follow [`WGS/README.md`](WGS/README.md) instead.

```bash
nextflow run . \
  -profile slurm \
  --samplesheet /path/to/master_samplesheet.csv \
  --rnaseq_results /path/to/stage1a_nf-core-rnaseq/results \
  --sarek_results /scratch/alpine/$USER/HNSCC_analysis/1_WGS/<batch> \
  --smrnaseq_results /path/to/stage1c_nf-core-smrnaseq/results \
  --outdir /path/to/results
```

See `docs/usage.md` for sample sheet format and full parameter reference.

## License

MIT — see `LICENSE`.
