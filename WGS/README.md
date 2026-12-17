# HNSCC WGS pipeline (tumor/normal pairs)

This folder runs the whole-genome sequencing (WGS) analysis for the HNSCC project, from FASTQ files to the tables
and figures in the WGS report. Each part runs on its own, without the rest of this repository. Batch 1
(30 patients, 60 libraries, ~25x) was analysed this way in Nov–Dec 2026; this README shows how to run a new batch.

There are two parts, and one command for each:

1. **nf-core/sarek 3.9.0**: alignment, somatic variant calling (Mutect2, Strelka2, MuSE), structural variants (Manta),
   copy number (ASCAT, CNVkit, Control-FREEC) and VEP annotation. Command: `sarek/run_sarek.sh` (section 2).
2. **Downstream modules**: QC, tumor/normal check, coverage, consensus calls, MSI, HPV, TP53, OncoKB, HRD. Command:
   `run_downstream.sh` (section 3). It submits every module with the right Slurm dependencies. The modules read
   sarek's output folder and never rerun sarek. Each one is in its own folder and can also be run alone.

Everything runs on CU Research Computing's **Alpine** cluster (Slurm + Singularity), billed to the lab allocation
`amc-general`. The figures are drawn at the end, either on your own computer or on Alpine.

```
WGS/
├── sarek/                     1. sarek launcher, samplesheet builder, Alpine configs
├── run_downstream.sh          2. submits every downstream module below, in order
├── Alpine_setup_postSarek/    one-time software setup for the downstream modules (+ shared hnscc_env.sh)
├── post_sarek_qc/             QC report: Picard metrics, somalier identity/sex/contamination, MultiQC
├── tn_check/                  checks which sample of each pair is really the tumor (allelic imbalance)
├── coverage_qc/               coverage, GC bias, and whether each driver gene can be assessed in each tumor
├── consensus_calls/           somatic consensus: SNVs >= 2 of Mutect2/Strelka2/MuSE, indels Mutect2 + Strelka2
├── msisensorpro/              MSI score per pair (MSIsensor-pro)
├── hpv_detection/             HPV type, load and integration sites (VIRUSBreakend)
├── tp53_check/                TP53 read-level check; the "low support" mutation list
├── wgs_figures/               bundles the small tables (figure_inputs.sbatch) and draws the figures (wgs_figures.R)
├── oncokb/                    OncoKB driver annotation (de-identified queries)
├── chord_hrd/                 homologous-recombination deficiency (CHORD)
├── ascat_refit/               optional diagnostic: refit ASCAT with other settings
└── docs/                      report spec, limitations, batch-1 decisions
```

Every script has a header at the top that says what it does, what it needs, what it writes, and which
overrides it takes. Read the header before you change a setting.

---

## 0. One-time setup

This is specifically for setup on a CU Alpine account. To run elsewhere will require modification.  

Prerequisites:  

**Alpine account** with access to the `amc-general` allocation. Your folders:
   - `/projects/$USER`: 250 GB, backed up. Software, containers and launch folders go here.
   - `/scratch/alpine/$USER`: large but **purged after 90 days without access**. Runs and results go here.<br/>
1. **Copy the code** onto Alpine. Only this `WGS/` folder is needed, not the rest of the repository. Either way
   below puts it at `/projects/$USER/HNSCC_multiomics_pipeline/WGS`, the path used in the rest of this README. If
   the repository has moved (for example to a lab GitHub account), change the URL.
   - **With git** (recommended: `git pull` gets later fixes). This downloads only `WGS/`:
     ```bash
     cd /projects/$USER
     git clone --filter=blob:none --no-checkout https://github.com/KatyW15/HNSCC_multiomics_pipeline.git
     cd HNSCC_multiomics_pipeline
     git sparse-checkout set --no-cone /WGS/
     git checkout main
     cd WGS
     ```
   - **Without git** (a one-time copy):
     ```bash
     mkdir -p /projects/$USER/HNSCC_multiomics_pipeline && cd /projects/$USER/HNSCC_multiomics_pipeline
     curl -sL https://github.com/KatyW15/HNSCC_multiomics_pipeline/archive/refs/heads/main.tar.gz \
       | tar xz --strip-components=1 HNSCC_multiomics_pipeline-main/WGS
     cd WGS
     ```

   Keep the folder layout as it is: the modules find each other's files through it (for example
   `../Alpine_setup_postSarek/hnscc_env.sh`).
2. **Manta config.** Check that `sarek/conf/manta_minEdgeObs4.ini` exists. The launcher installs it, together
   with `sarek/conf/sitecustomize.py`, into `/projects/$USER/software/py_sitecustomize`. If the file is missing,
   rebuild it from the Manta container that sarek pulled. It is Manta's default config with one line changed:
   ```bash
   IMG=$(ls /projects/$USER/singularity_images/*manta*.img | head -1)
   singularity exec "$IMG" bash -c 'cat "$(dirname "$(readlink -f "$(command -v configManta.py)")")/configManta.py.ini"' \
     | sed 's/^minEdgeObservations *=.*/minEdgeObservations = 4/' > sarek/conf/manta_minEdgeObs4.ini
   ```
3. **OncoKB token.** Register at <https://www.oncokb.org/account/register> (an academic license is free). Then put
   the API token in `~/.oncokb_token` and run `chmod 600 ~/.oncokb_token`. Tokens expire; renew the token on the
   website when that happens.
4. **install downstream software** (about 2 h; needs internet, which compute nodes have):
   ```bash
   sbatch Alpine_setup_postSarek/Alpine_setup_postSarek.sh
   MODE=check bash Alpine_setup_postSarek/Alpine_setup_postSarek.sh       # status of every module
   ```
   It installs:
   - `r_env`: the R container and R packages.
   - `oncokb`: the OncoKB annotator.
   - `clinvar`: the ClinVar VCF.
   - `msisensorpro`: the MSIsensor-pro container, the GRCh38 FASTA and the microsatellite list.

   Everything goes under `/projects/$USER/software/hnscc`. Rerunning it is safe: modules that are already
   complete are only checked.

   Two modules download their own large files on first use:
   - **HPV detection:** the VIRUSBreakend database, ~54 GB, into `/scratch/alpine/$USER/software/virusbreakend`.
     Because of the scratch purge, keep a copy on projects or PetaLibrary and pass it with `DB=`. Or re-download on scratch after 90-day purge.
   - **QC:** the somalier sites file.

**Alpine notes**
- Compute nodes can reach GitHub, PyPI, Docker Hub, NCBI and OncoKB. EBI (`ftp.ebi.ac.uk`) is blocked: download
  anything from there on your own computer and upload it.
- **Lists in `--export`:** `sbatch --export=ALL,VAR=value` splits at every comma. So list values in these
  scripts use `:` (for example `PAIRS=a:b`).
- **Array jobs:** they run all tasks at once on cpu-normal; no `%N` throttle is needed.
- Output logs are written to the folder where the job was submitted (usually scripts). To organize logs, submit sbatch scripts from their sub-folders.

---

## 1. Make the sarek samplesheet

The master samplesheet (one row per library) is kept outside the repo because it holds FASTQ paths for every data
type. Its columns are:

`patient_id, batch_id, tissue, hpv_status, sex, modality, sample_id, fastq_1, fastq_2, ...`

```bash
python3 sarek/make_sarek_samplesheet.py --master /path/to/master_samplesheet.csv --batch batch2 \
    --out /projects/$USER/HNSCC_analysis/samplesheets/batch2_sarek.csv --check-files
```

The script keeps the `wgs` rows and writes `patient,sex,status,sample,lane,fastq_1,fastq_2`, with
status 1 = tumor and sample = `<patient>_tumor_wgs` / `<patient>_normal_wgs`. It stops if anything is
inconsistent.

> **Tumor/normal labels: read this.** In batch 1, the sequencing core's sample key had its Tumor/Normal column
> **reversed for every WGS library**. The core's own sample names were right (odd library number = normal,
> e.g. `1N`; even = tumor, e.g. `1T`). The first sarek run used the wrong column, and every somatic result had to
> be redone.
>
> For a new batch:
> - Fill `tissue` from the core's sample names, not from a typed Tumor/Normal column.
> - No script in this folder renames or flips tumor/normal labels. If a label is wrong, fix the samplesheet and
>   rerun.
> - Three checks catch a swap:
>   - `run_sarek.sh` checks the library-number parity (`LIBRARY_PARITY`).
>   - `tn_check` checks the genomes themselves after sarek.
>   - The QC report's somalier step checks sample identity.

---

## 2. Run sarek

The Nextflow "head" process has to stay alive for days, and it submits every task to Slurm itself. Run it with
**bash inside tmux on Alpine's `persistence1` node** (the node for long-running workflow managers), not with
sbatch:

```bash
tmux new -s sarek_batch2
ssh persistence1
cd /projects/$USER/HNSCC_multiomics_pipeline/WGS/sarek
NAME=batch2 SHEET=/projects/$USER/HNSCC_analysis/samplesheets/batch2_sarek.csv \
  bash run_sarek.sh 2>&1 | tee -a /scratch/alpine/$USER/HNSCC_analysis/slurm_out/sarek_batch2_$(date +%F).log
# detach: Ctrl-b d      reattach: tmux attach -t sarek_batch2
```

- **Before it starts**, the launcher checks the samplesheet and the FASTQs. It also renders `conf/alpine.config`
  and `conf/sarek_overrides.config` with your paths and copies them, the sheet and itself into the output folder.
- **To resume** after a crash or a cluster maintenance, run the same command again (`-resume` is built in). It
  refuses to resume with a different samplesheet.
- **Folders.** The batch name sets all of them:
  - Results: `/scratch/alpine/$USER/HNSCC_analysis/1_WGS/<NAME>`. This is `BATCH` in every step below.
  - Work dir: `/scratch/alpine/$USER/sarek_nextflow/<NAME>/work`. It needs several TB: check `curc-quota` first.
    Batch 1 filled the scratch quota once.
  - Launch folder: `/projects/$USER/HNSCC_analysis/runs/<NAME>`.
- **Tools:** `mutect2,strelka,muse,ascat,cnvkit,controlfreec,manta,vep` on `--genome GATK.GRCh38`,
  with `--trim_fastq` and `--vep_include_fasta`.
  - MuSE converts every CRAM to BAM in the work dir, which costs about 50–60 GB per sample.
  - Batch 1 ran MuSE as a second, separate sarek run (`--step variant_calling`) from its CRAMs. Having it in the
    main run is the intended setup, but it has not been run that way yet.
  - Batch 1's MuSE output was afterwards moved into the batch folder (`batch1_final/variant_calling/muse` and
    `annotation/muse`), so batch 1 has the same layout as a future batch. The rest of that run (its MultiQC,
    pipeline_info, reports, and sarek's one-pair MSI result) is kept in `batch1_final/muse_run/`.
- **MSIsensor-pro is left out of sarek on purpose.** With a custom microsatellite list, sarek 3.9.0 ran it for
  only one of 30 pairs, so MSI runs as its own module below.
- **How long it takes:** batch 1 took several days of compute. Most delays were queueing or cluster problems.

**Known sarek problems on Alpine.** The fixes are already in `sarek/conf/`; the reasons are in the config
comments.

| Symptom | Cause | Fix in place |
|---|---|---|
| Manta/Strelka tasks run for hours and do nothing | pyflow hangs on a localhost SMTP probe on Alpine nodes (since 2026-10) | `sitecustomize.py` on PYTHONPATH for every Manta/Strelka process |
| Manta somatic takes 3+ days | chimeric, GC-biased libraries | `minEdgeObservations = 4` (74 h → 22 h, somatic SVs kept) |
| BWA/MuSE jobs sit in the queue for days | `process_high` asks for 96 h on cpu-long | shorter limits on cpu-normal; retries move to cpu-long |
| "could not open image" at task start | scratch purge deleted containers | images live in `/projects/$USER/singularity_images` |
| Slurm refuses a job (>24 h on cpu-normal) | default QoS | jobs over 24 h go to cpu-long automatically |

**Keep the sarek work dir until every downstream module has finished.** Several modules take the reference FASTA
and its indexes from it. After that, delete it: it holds several TB.

---

## 3. Downstream modules

When sarek has finished, submit all the modules with one command, from a login node:

```bash
cd /projects/$USER/HNSCC_multiomics_pipeline/WGS
BATCH=/scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2 \
CLINICAL=/path/to/master_samplesheet.csv \
  bash run_downstream.sh
```

- It returns in seconds. The jobs then run on their own and you can log off. The QC report (~12 h) and HPV take
  the longest; times for each module are in the table below.
- **Before submitting, it checks** that sarek finished (`multiqc/multiqc_report.html` exists), that the sarek work
  dir is still there, that `CLINICAL` has `patient_id` and `sex` columns, and that the OncoKB token exists.
- It prints every job ID and saves them to `$BATCH/downstream_jobs_<date>.tsv`. Follow them with `squeue -u $USER`.
- **Options:**
  - `DRY_RUN=1`: show what would be submitted, without submitting.
  - `SKIP=hpv_detection:msisensorpro`: leave those modules out (for example, ones that already finished).
  - `FORCE=1`: submit even if sarek does not look finished.
- **If a module fails**, the jobs waiting for it stay pending with the reason `DependencyNeverSatisfied`. Cancel
  them (`scancel <id>`), fix the problem, then rerun with the finished modules in `SKIP=`, or submit the rest by hand
  as below.
- Not included: `ascat_refit` (an optional diagnostic) and the figures (drawn after download, see "Figures and
  tables").

Each module writes into `$BATCH/<module>/` and its log into its own folder here. The modules that make something to
download also put a `.tgz` in `/scratch/alpine/$USER/transfer/`. When the jobs finish, go through the "Check when
done" column of the table below.

### Running one module by hand

To rerun one module, or to test on a few samples, submit its script yourself. Set the batch once per shell
(`sbatch` passes your environment to the job), and **submit each script from its own folder**, because some modules
copy their helper files from the folder you submitted from:

```bash
export BATCH=/scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2
cd /projects/$USER/HNSCC_multiomics_pipeline/WGS
(cd consensus_calls && sbatch consensus_calls.sbatch)
```

A module that has more than one step submits its later steps itself.

### Order

`run_downstream.sh` follows this order. By hand, wait for each arrow.

```
sarek ─┬─ post_sarek_qc ── tn_check
       ├─ coverage_qc ───────────────────────────────┐
       ├─ tp53_check ────────────────────────────────┤
       ├─ msisensorpro                               │
       ├─ hpv_detection ─────────────────────────────┤
       └─ consensus_calls ── figure_inputs ─┬─ oncokb ┤
                                            ├─ chord_hrd
                                            └─────────┴─ wgs_figures.R (figures)
```

Everything in the first column can be submitted at once, as soon as sarek has finished.

| Step | Command (from `WGS/`) | Time | Check when done |
|---|---|---|---|
| QC report | `(cd post_sarek_qc && sbatch post_sarek_qc.sbatch)` | ~12 h | `qc/report/<batch>_qc_report.html`; somalier relatedness: each tumor pairs with its own normal |
| Tumor/normal check | `(cd tn_check && sbatch tn_check.sbatch)` (after the QC setup step: it uses the somalier sites file) | ~2 h | `tn_check/<batch>_tn_check.tsv`: no pair "SWAPPED"; every normal has ~0 imbalanced windows ("unclear" = tumor too quiet or impure to tell; batch 1 had 7) |
| Coverage QC | `(cd coverage_qc && sbatch coverage_qc.sbatch)` | hours | `qc/coverage_qc/coverage_qc_report.html`; all samples present |
| TP53 check | `(cd tp53_check && sbatch tp53_check.sbatch)` | ~1 h | `tp53_check/<batch>_tp53_summary.tsv` and `_low_support.tsv` |
| MSI | `(cd msisensorpro && sbatch msisensorpro_pairs.sbatch)` | hours | `msisensorpro/msisensorpro_summary.tsv`: every pair present |
| HPV | `(cd hpv_detection && sbatch hpv_detection.sbatch)` | ~1–3 h per CRAM | `hpv/hpv_summary.tsv`: one row per CRAM; samples with no virus say NO_VIRUS, failures NO_RESULT |
| Consensus calls | `(cd consensus_calls && sbatch consensus_calls.sbatch)` | ~1–3 h | the summary at the end of the log: `pairs with output: N / N`, mode `3callers` |
| Figure inputs | `(cd wgs_figures && sbatch figure_inputs.sbatch)` | ~1 h | `transfer/<batch>_figure_inputs.tgz` |
| OncoKB | `(cd oncokb && sbatch --export=ALL,CLINICAL=/path/master_samplesheet.csv oncokb.sbatch)` | minutes | `oncokb/drivers_per_patient.tsv`; it uses coverage_qc and tp53_check output if present |
| CHORD (HRD) | `(cd chord_hrd && sbatch chord_hrd.sbatch)` | minutes | `chord/chord_predictions.tsv` |
| ASCAT refit (optional) | `(cd ascat_refit && sbatch ascat_refit.sbatch)` | hours | only if ASCAT fits look wrong, see section 5 |

To run a module on a few samples first, use the overrides documented in each script's header:
`PAIRS=`, `SAMPLES=` or `PATIENTS=`, with `:` between items.

### Figures and tables

Download the bundles from `/scratch/alpine/$USER/transfer/`: figure inputs, HPV, coverage QC, TP53 check and
OncoKB. Then draw the figures with R 4.5. The package list is in `Alpine_setup_postSarek/r_packages.R`.

```bash
Rscript wgs_figures/wgs_figures.R inputs=<figure_inputs folder> out=figures_batch2 \
  clinical=master_samplesheet.csv hpv=<hpv folder> coverage=<coverage_qc folder> \
  lowsupport=<tp53_check folder> oncokb=<oncokb folder> formats=pdf,png
Rscript hpv_detection/hpv_results_table.R hpv=<hpv folder> out=hpv_tables clinical=master_samplesheet.csv
```

- `wgs_figures.R` lists every option in its header. Copy number is drawn from CNVkit by default (`cn=cnvkit`);
  see section 5.
- To run the same thing on Alpine instead:
  `source Alpine_setup_postSarek/hnscc_env.sh; hnscc_R wgs_figures/wgs_figures.R ...`.

---

## 4. After the batch

- **Delete the sarek work dir**, `/scratch/alpine/$USER/sarek_nextflow/<NAME>`, once every module above has
  finished. Nothing reads it after that.
- **Copy what you keep off scratch**: CRAMs, VCFs, `consensus/`, `hpv/`, `qc/` and the module tables. PetaLibrary
  (`/pl/active/Dermatology_WangLab`) is the place for them. Anything left on `/scratch` is deleted 90 days after
  its last access.

---

## 5. Decisions and known issues from batch 1

What was decided on batch 1, and why. Apply the same rules to new batches unless the data say otherwise. The
details are in `docs/report_spec.md` and `docs/limitations_and_qc.md`.

- **Library quality.** The batch-1 libraries were GC-biased and partly chimeric:
  - median depth was ~10x in tumors and ~20x in normals;
  - GC-rich exons were badly covered. TP53's coding sequence had a median of ~2x in tumors.

  This limits most results below. `coverage_qc` measures it for each batch.
- **Somatic consensus.**
  - SNVs need >= 2 of Mutect2 PASS, Strelka2 PASS and MuSE. Indels need Mutect2 PASS and Strelka2 PASS.
  - If Mutect2 filtered a call, MuSE and Strelka2 together can override it, except when the filter was
    `panel_of_normals`, `germline` or `orientation`.
  - Why `orientation` is blocked: in one batch-1 tumor, 12,000 "rescued" calls were G>T/C>A oxidative damage
    (8-oxoG) that only Mutect2's orientation model catches.
  - After each run, check the `rescued` column of the consensus summary for outliers.
- **TP53 / low support.** Mutations the consensus misses but the reads show weakly are listed by `tp53_check` as
  "low support": >= 2 tumor alt reads, 0 in the normal, coding or splice site. They are drawn as their own mark
  on the oncoprint and never counted in TMB.
- **Not assessable.** Where coverage cannot detect a mutation (detection power < 0.5), driver genes are shown as
  "not assessable", not as wild type.
- **Copy number.** ASCAT fits were implausible for 25 of 30 batch-1 tumors (30–440 Mb called homozygously
  deleted), and refitting did not fix them. Copy number comes from CNVkit (`cn=cnvkit`). Report ASCAT purity and
  ploidy only where its fit passes the checks in `wgs_figures.R`.
- **MSI.**
  - There is no validated MSIsensor-pro cutoff for WGS; exome cutoffs do not transfer.
  - Report the score as a continuous value. Call MSI-high only for a clear outlier with independent
    mismatch-repair evidence.
  - Batch 1: scores 0–0.36%; all 30 called MSS.
- **HPV.**
  - Tumor HPV copies per cell decide the call:
    - < 1.5: trace (counted negative);
    - 1.5–5: HPV+ (low);
    - >= 5: HPV+ (high).
  - Batch 1 agreed with the clinical status for 30 of 30 patients.
  - Trace HPV in normals, or a different type than the tumor, is cross-sample contamination.
  - An HIV-1 hit in one sample was lentiviral vector sequence (a lab contaminant). Report it as such, never as
    HIV.
- **Tumor DNA in normals.** The normals are adjacent tissue. In a few batch-1 pairs, 10–30% of tumor variant
  sites had alt reads in the normal (`tp53_check` summary). This lowers sensitivity for those pairs.
- **OncoKB.** Queries are de-identified: random sample IDs, with no patient IDs, read counts or VAFs. The
  key that maps them back stays in `oncokb/private/` on Alpine.
- **QC report thresholds** (`post_sarek_qc/qc_thresholds.json`) are provisional. They were drafted on batch 1 and
  have not been reviewed yet. Use the report to inspect each batch, not to exclude samples automatically.

## Relation to the rest of this repository

The rest of the repo (`main.nf`, `stage1/`, `modules/`) is the multi-omics pipeline (RNA-seq, circRNA, smRNA,
integration), which is still in development. It has a Nextflow port of the HPV module (`modules/local/hpv/`).
That port has not been run on Alpine. For WGS, use `hpv_detection/hpv_detection.sbatch` here: it is the version
that produced the batch-1 results.
