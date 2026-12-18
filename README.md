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
| **circRNA-seq** | separate repository: [custom_circRNAseq_pipeline](https://github.com/KatyW15/custom_circRNAseq_pipeline) | **Runs, partially complete.** CIRI2 detection + CIRIquant quantification, RNase R correction, edgeR tumor vs normal. CIRCexplorer2 and find_circ not added yet. |
| Total RNA-seq, smRNA-seq | [`stage1/`](stage1/README.md) | nf-core/rnaseq and smrnaseq launch scripts; untested |
| Nextflow version of everything (circRNA, HPV, cross-omics integration) | `main.nf`, `workflows/`, `subworkflows/`, `modules/`, `bin/` | **In development, does not run yet.** Do not use it for analysis. |

## How to run

Both runnable sections are built for CU Research Computing's **Alpine** cluster (Slurm + Singularity/conda) and
start from the same master samplesheet (one row per library: `patient_id, batch_id, tissue, hpv_status, sex,
modality, sample_id, fastq_1, fastq_2, ...`). The samplesheet holds FASTQ paths, so it is kept on Alpine, not in
this repository.

### WGS

Everything is in [`WGS/README.md`](WGS/README.md). You only need the `WGS/` folder, and that README shows how to
download just that folder. After the one-time setup, a batch is three commands:

```bash
cd /projects/$USER/HNSCC_multiomics_pipeline/WGS

# 1. sarek, in a tmux session on Alpine's persistence1 node (runs for days)
NAME=batch2 SHEET=/path/to/batch2_sarek.csv bash sarek/run_sarek.sh

# 2. when sarek has finished: every downstream module, submitted with one command
BATCH=/scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2 CLINICAL=/path/to/master_samplesheet.csv \
  bash run_downstream.sh

# 3. when those jobs have finished: the key results in one folder (<batch>/results/) and one download
BATCH=/scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2 bash collect_results.sh
```

The sarek samplesheet is made from the master samplesheet with `WGS/sarek/make_sarek_samplesheet.py`. Read the
tumor/normal warning in the WGS README first.

### circRNA-seq

The circRNA analysis lives in a separate repository:
<https://github.com/KatyW15/custom_circRNAseq_pipeline>. It is a set of `sbatch` scripts run one step at a time,
in the order of the step table in its README:

1. QC and trimming (FastQC, fastp)
2. BWA-MEM mapping
3. CIRI2 detection and the consensus BSJ set
4. CIRIquant quantification
5. RNase R correction with the matched total RNA-seq
6. Validation in total RNA-seq
7. Count matrices, edgeR differential expression (tumor vs normal, paired by patient) and annotation

```bash
cd /projects/$USER && git clone https://github.com/KatyW15/custom_circRNAseq_pipeline.git
```

Before running, follow its **"Before you run"** section: the scripts need your paths, e-mail and array ranges, and
six conda environments (`software_requirements.md`). Its `circRNA_analysis_pipeline_outline.txt` explains each
parameter choice.

### Nextflow pipeline (in development)

`main.nf` and the folders under it are a Nextflow port meant to combine all data types eventually. It has not run
end to end. For WGS and circRNA, use the two sections above. `docs/usage.md` describes its planned parameters.

## License

MIT — see `LICENSE`.
