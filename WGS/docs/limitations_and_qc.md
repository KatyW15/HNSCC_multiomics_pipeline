# WGS results: data quality and limitations

Companion to the WGS results report (`report_spec.md`). It records what the sequencing data can and cannot support,
so that negative results (for example "no TP53 mutation") are read correctly.

Status: draft, 2026-12-04. Numbers marked *(batch 1 QC)* come from the original batch-1 QC report. That run had
the same FASTQs, and so the same libraries, as batch1_final, so library metrics carry over. Numbers marked
*(tnfix)* come from the superseded batch1_tnfix run (correct tumor/normal pairing; code tests only). Update every
number from batch1_final once it finishes.

## 1. Cohort and design

- 30 HNSCC patients (15 HPV+, 15 HPV−). Each has whole-genome sequencing of the tumor and a matched normal, at a
  target of about 20× (nf-core/sarek 3.9.0, GRCh38).
- **The normals are adjacent normal tissue, not blood.**
  - In head and neck cancer, mucosa next to a tumor can carry tumor cells or early mutant clones (field cancerization).
  - A mutation present in both samples looks germline or like an artefact and is filtered out.
  - The tumor DNA in each normal will be estimated once variant calling finishes (tp53_check, full mode).
- The batch-1 sample key had tumor and normal reversed for all 60 libraries. batch1_final was rerun from FASTQ
  with a corrected samplesheet, so names, labels and outputs agree.
  - The labels will be checked again from the data (tn_check, somalier) before results are used.

## 2. Sequencing quality

*(batch 1 QC; Picard / mosdepth / somalier; median and range over 30 samples per tissue)*

| Metric | Tumor | Normal | Comment |
|---|---|---|---|
| Mean coverage | 20.7× (16.0–24.7) | 21.4× (18.1–27.4) | on target |
| **Median coverage** | **8× (4–18)** | **16× (5–22)** | half the mean in tumors: coverage is very uneven |
| % of genome ≥10× | 46% (37–89) | 65% (41–94) | much of the tumor genome is below 10× |
| % of genome ≥20× | 33% (27–46) | 42% (31–53) | |
| GC dropout | 4.2 (0.1–10.5) | 3.6 (0.1–7.5) | reads missing from GC-rich regions; worse in tumors |
| AT dropout | 1.8 (0.6–9.1) | 1.2 (0.6–6.8) | |
| Relative coverage of 60–79% GC windows | 0.73 (0.32–1.34) | 0.80 (0.50–1.24) | 1.0 = no bias; several tumors at ~0.3 |
| Duplication | 22% (16–27) | 20% (14–24) | acceptable |
| Chimeric read pairs | 10% (4–33) | 20% (5–46) | high in some libraries |
| Median insert size | 304 bp | 296 bp | normal |
| Tumor/normal relatedness | 0.99–1.00 | | every pair is the same person |
| Contamination, GATK (normals) | | 1.6% (0.5–4.1) | low |
| Contamination, somalier CHARR | 16.7% (14–21) | 15.8% (12–24) | high in *every* sample, which does not fit the GATK values; not yet explained |

- Genetic sex matched the records for all 60 samples.
- The main problem is **GC bias, worse in tumors**. A mean of 20× hides a median of about 8× in tumors.
  - The tumor libraries likely came from lower-quality DNA or a more PCR-dependent preparation. To confirm with the
    sequencing core: FFPE or fresh-frozen? PCR-free or PCR-amplified?

**QC verdict (batch1_final QC report, thresholds reviewed and approved 2026-12-11).** No sample is excluded from
analysis because of QC; warn/fail grades are caveats.
- Identity is clean: every tumor pairs with its own normal, nothing matches another patient (highest 0.37, caused by
  one slightly contaminated normal looking mildly similar to everyone), and genetic sex matches for all 60.
- Contamination (GATK): no sample over 5%; 3 normals between 3% and 4.2%.
- 6 tumors fail:
  - 5 on GC/AT bias (4 with GC dropout > 9; 1 with AT dropout 9.1);
  - 1 on mapping: only 84% of reads aligned (all others >= 91%), plus the lowest depth (16x) and no ASCAT fit.
    Recorded as a note; the unaligned reads were not investigated (user decision 2026-12-11).

## 3. GC bias: consequences

Any region rich in G and C bases is under-covered, much more in tumors than in normals.

### TP53

From the tp53_check reads-only run on batch1_final, 2026-12-04:
- Across TP53's 1,182 coding bases, tumors have a median of about **2×** coverage (0.4–13.8×) and normals about 6×.
- TP53 gets about a quarter of a tumor's median coverage.
- Its coverage tracks each sample's median coverage (Spearman rho 0.91) and GC dropout (rho −0.70).
- At 1–4 reads, a heterozygous mutation shows 0–2 mutant reads, which no caller can detect.
- **So the absence of TP53 mutations (0/30 in tnfix, against ~85% of HPV− tumors in TCGA) mainly reflects missing
  coverage. It is not evidence of TP53-wild-type tumors.**
- Only 3 tumors have usable TP53 coverage (13.8×, 9.1× and 6.7×). None shows a coding
  mutation.
- One tumor shows a possible C238Y (3 of 6 reads). It awaits the variant calls.

### Other GC-rich regions

- **Other drivers:** genes such as NOTCH1, CDKN2A, HRAS and the TERT promoter are GC-rich and are expected to lose
  sensitivity in the same way. Section 4 measures this gene by gene.
- **TMB is underestimated.** Mutations are missed in under-covered regions. The genome-wide TMB denominator is the
  callable genome per pair (tumor ≥10×, normal ≥6×; `callable_mb.py`), not a fixed 2,900 Mb, so the
  rate is per callable megabase. Coding TMB uses a fixed 38 Mb and is not corrected.
- **Copy number:** CNVkit "losses" of the GC-rich chromosomes 16, 17, 19 and 22 appear in many tumors *(tnfix)*.
  - They define one of the three copy-number clusters (C1) in figure 13. 19p/19q loss appears in more than half of
    every cluster.
  - CNVkit compares each tumor with its own normal, so only a *difference* in GC bias between the two matters.
  - Partial support for an artefact (2026-12-04, batch-1 QC metrics vs the tnfix clusters):
    - tumors that lose more GC-rich coverage relative to their normal have more GC-rich arm losses (Spearman rho −0.33);
    - AT-rich arms (4, 5q, 13, 18q) show no such link (rho −0.01);
    - C1 tumors have the largest tumor-vs-normal GC deficit (median −0.21 in relative coverage of 60–79% GC windows,
      against +0.02 in C2 and −0.07 in C3).
  - So GC bias probably contributes to these calls but does not explain them all. Interpret those regions and
    cluster C1 with caution until batch1_final (and an ASCAT refit) can be compared.

## 4. Driver-gene detectability

*(coverage_qc on batch1_final, 2026-12-04; markduplicates CRAMs (same reads as the final recalibrated CRAMs);
`coverage_qc/results_batch1_final_2026-12-04/`)*

For each of the 41 driver genes and the TERT promoter, in each tumor (`cds_pair_gene.tsv`):
- coverage of the canonical coding sequence;
- **% callable**: coding bases with tumor ≥10× and normal ≥6×;
- **detection power**: the chance of seeing ≥3 mutant reads for a mutation at 25% VAF (heterozygous, 50% purity),
  averaged over the coding bases.

**Coverage differs enormously between genes.**
- Median tumor depth ranges from about 2× (TP53, KEAP1) to about 100× (NFE2L2, FBXW7, FAT1).
- Genome-wide, tumors have a mean of ~20× but a median of ~8×.
- Gene GC content explains only part of it: Spearman rho −0.37 between coding GC% and median tumor depth. Some
  AT-rich genes (RB1, CASP8) are also poorly covered and some GC-rich ones (ZNF750, SOX2) well covered. The GC content
  of the wider region, and possibly local copy number, matter too.

| Group (tumors with power < 0.5) | Genes |
|---|---|
| **Poor: ≥15 of 30** (absence of a mutation means little) | TERT_promoter, KEAP1, TP53, FGFR3, E2F1, RB1, HRAS, CASP8, NOTCH1, ERBB2, EP300, HLA-B, CREBBP |
| **Partial: 5–14 of 30** | FGFR1, HLA-A, CDKN2A, TRAF3, CCND1, AJUBA, KMT2D, MYC |
| **Good: <5 of 30** | FADD, PTEN, CUL3, RAC1, YAP1, NSD1, CYLD, PIK3CA, ARID1A, KMT2C, BIRC2, SOX2, FAT1, EGFR, B2M, TP63, TGFBR2, CDK6, NFE2L2, FBXW7, ZNF750 |

| Gene | CDS GC % | Median tumor depth | Median normal depth | Median % callable | Median detection power | Tumors with power < 0.5 (of 30) |
|---|---|---|---|---|---|---|
| TERT_promoter | 78 | 3.1× | 6.8× | 0% | 0.01 | 27 |
| KEAP1 | 62 | 2.4× | 4.9× | 0% | 0.01 | 29 |
| TP53 | 57 | 2.2× | 7.2× | 0% | 0.02 | 29 |
| FGFR3 | 66 | 7.3× | 18.1× | 19% | 0.28 | 20 |
| E2F1 | 65 | 7.3× | 12.2× | 34% | 0.30 | 26 |
| RB1 | 39 | 12.4× | 16.4× | 36% | 0.35 | 29 |
| HRAS | 59 | 9.1× | 21.1× | 33% | 0.39 | 17 |
| CASP8 | 45 | 10.8× | 14.6× | 42% | 0.41 | 22 |
| NOTCH1 | 66 | 10.6× | 19.9× | 48% | 0.43 | 17 |
| ERBB2 | 61 | 14.1× | 19.6× | 50% | 0.46 | 16 |
| EP300 | 52 | 16.8× | 21.9× | 48% | 0.49 | 15 |
| HLA-B | 64 | 17.2× | 14.1× | 56% | 0.49 | 16 |
| CREBBP | 57 | 16.1× | 24.5× | 55% | 0.52 | 15 |
| FGFR1 | 57 | 14.5× | 21.1× | 64% | 0.53 | 12 |
| HLA-A | 64 | 19.8× | 17.6× | 59% | 0.58 | 11 |
| CDKN2A | 72 | 14.0× | 22.3× | 68% | 0.60 | 9 |
| TRAF3 | 52 | 19.1× | 22.8× | 64% | 0.60 | 10 |
| FADD | 62 | 30.9× | 31.2× | 66% | 0.64 | 4 |
| PTEN | 38 | 25.9× | 26.1× | 70% | 0.64 | 4 |
| CUL3 | 39 | 20.5× | 22.4× | 71% | 0.65 | 2 |
| RAC1 | 48 | 17.9× | 17.4× | 70% | 0.65 | 4 |
| YAP1 | 56 | 32.8× | 29.9× | 71% | 0.68 | 0 |
| NSD1 | 47 | 32.5× | 28.9× | 71% | 0.68 | 0 |
| CYLD | 43 | 27.6× | 28.0× | 71% | 0.69 | 1 |
| PIK3CA | 39 | 30.4× | 25.7× | 77% | 0.73 | 0 |
| CCND1 | 61 | 23.4× | 29.1× | 76% | 0.74 | 7 |
| ARID1A | 60 | 41.2× | 38.2× | 79% | 0.77 | 0 |
| AJUBA | 64 | 22.2× | 23.4× | 89% | 0.77 | 10 |
| KMT2C | 46 | 34.1× | 33.4× | 82% | 0.79 | 0 |
| KMT2D | 60 | 33.9× | 36.6× | 87% | 0.82 | 6 |
| BIRC2 | 40 | 30.4× | 34.5× | 93% | 0.89 | 0 |
| MYC | 59 | 25.9× | 25.6× | 97% | 0.89 | 5 |
| SOX2 | 66 | 39.7× | 27.8× | 93% | 0.89 | 0 |
| FAT1 | 46 | 80.3× | 53.8× | 90% | 0.89 | 0 |
| EGFR | 54 | 58.4× | 46.1× | 96% | 0.93 | 0 |
| B2M | 46 | 26.6× | 31.4× | 100% | 0.94 | 3 |
| TP63 | 52 | 75.5× | 52.4× | 100% | 0.95 | 0 |
| TGFBR2 | 52 | 56.1× | 49.4× | 97% | 0.96 | 0 |
| CDK6 | 52 | 44.9× | 39.2× | 100% | 0.96 | 0 |
| NFE2L2 | 43 | 99.5× | 59.2× | 98% | 0.98 | 0 |
| FBXW7 | 44 | 94.8× | 65.7× | 100% | 0.98 | 0 |
| ZNF750 | 59 | 44.0× | 43.5× | 100% | 1.00 | 0 |

Consequences:
- **Mutation frequencies for the "poor" genes are lower bounds.** This includes the main HNSCC tumor suppressors
  TP53, CASP8, NOTCH1, RB1 and HRAS. The oncoprint and the summary table mark them "low coverage" per tumor
  (below), and the oncoprint's left bar gives % altered among tumors with adequate coverage only.
- **Genes with good coverage can be compared with TCGA directly:** PIK3CA, FAT1, NFE2L2, FBXW7, TP63, ZNF750,
  KMT2C/D, NSD1, ARID1A.
- **The TERT promoter** (78% GC) has low coverage in 27/30 tumors, so the absence of C228T/C250T calls means
  nothing.
- **Amplification-only drivers** (CCND1, MYC, SOX2, CDK6, ...) are called from copy-number segments; their
  coding-exon coverage does not limit amplification calls.

Not yet covered: 10 of 60 samples had no per-window coverage file when the job ran (sarek was mid-run), so their
genome-wide coverage/GC figures are missing. The driver-gene numbers cover all 60. Rerun on the recalibrated CRAMs
when sarek finishes.

Use in the report:
- Table here: per gene, the cohort median % callable and detection power, and the number of tumors with power < 0.5.
- **Built (2026-12-04): "low coverage" instead of wild type** (called "not assessable" until 2026-12-15). Rule since 2026-12-15: fewer than 50% of the gene's
  coding bases callable in that tumor (tumor >= 10x and normal >= 6x) and no driver mutation found. (Until 12-15 the
  rule was detection power < 0.5; the two agree for 97.5% of gene x tumor cells, and % callable is simpler to
  explain. The power figures above are kept as a description of coverage.) Shown in:
  - **main oncoprint** (`wgs_figures.R coverage=`): grey bar; the left bar shows % altered among tumors where the gene
    has adequate coverage; tier-1 mutation drivers stay in the figure even with no detected alteration (so TP53 is shown);
  - **figure 13** (clustered CN heatmap) mutation tracks: dark grey;
  - **summary-table driver columns** (`oncokb_post.R coverage=`): the value "low coverage", plus
    `n_driver_genes_low_coverage`.
- Only genes whose driver-list alteration includes mutation are masked. Amplification-only genes (CCND1, MYC, SOX2,
  ...) come from copy-number segments, not coding-sequence depth.
- A tumor with a detected alteration always counts as assessed.
- **Figures 02 and 02b are masked the same way, but only for the genes coverage_qc profiled.** Its gene list
  comes from mutation counts, not from the driver list, so most of its genes had no coding-depth profile. Added
  2026-12-15: `coverage_qc/always_genes.txt` lists the 21 non-driver genes of that figure and their CDS was appended to
  `target_cds_gencode_v46.bed`, so the next coverage_qc run covers all of them. Until that run, the figure hatches only
  NOTCH1, KMT2D, FAT1 and PIK3CA, and names the unchecked genes in its caption.

## 5. Somatic variant calling

- **Two-caller consensus.** Mutations are kept only when both Mutect2 and Strelka2 call them. In tnfix the two agreed
  on a median of only ~13% of SNVs, consistent with noisy, uneven coverage.
  - A third caller (MuSE) and a "2 of 3" rule for SNVs are planned.
- **Panel of normals.** Mutect2 used GATK's public 1000 Genomes panel of normals (blood donors). A panel built from
  this cohort's normals could remove more artefacts.
- **Adjacent normals.** See section 1.
- **Low depth limits subclonal detection.** At a median of about 8×, low-VAF (subclonal) mutations are rarely detectable.
- **Protein changes (VEP).** In tnfix they were empty because VEP ran without the reference FASTA. batch1_final adds
  it (`--vep_include_fasta`); still to verify.

## 6. Copy number

- **ASCAT** (purity/ploidy-corrected copy number) fitted plausibly in only 4/30 tumors *(tnfix)*. Most fits chose too
  low a ploidy, so one-copy losses read as deletions of both copies. A refit is prepared (`ascat_refit/`).
- **CNVkit is used for every tumor** (`cn=cnvkit`, the default since 2026-12-03), so all tumors share one scale.
  - CNVkit values are not corrected for purity: a low-purity tumor looks flatter, and events can be missed.
  - Without ASCAT there are no LOH fraction, genome-doubling or clonality estimates.
- **Possible GC artefacts** on chromosomes 16, 17, 19 and 22: see section 3.
- **Male chrX** is shifted so that a single X copy reads as normal (not as a loss).
- The copy-number clusters in figure 13 separate only weakly: silhouette ≤ 0.17 for every number of clusters tried.
  Read them as tendencies, not subtypes.

## 7. Other analyses

- **Driver annotation.** OncoKB (data v7.8) labels driver events on the main oncoprint. Its knowledge is curated
  mostly from other cancer types; an unannotated mutation is not necessarily a passenger.
- **circRNA biogenesis genes.** Every non-synonymous mutation counts (no OncoKB filter), so this flag includes
  passenger mutations by design.
- **HRD (CHORD)** needs ≥100 indels per tumor. 10/30 tnfix tumors fell short ("cannot be determined").
- **MSI** has not been assessed yet (MSIsensor-pro is planned with the MuSE rerun).
- **HPV from WGS** has not been run yet (VIRUSBreakend). Until then, HPV status is the clinical status.
- **Germline variants.** Sharing is on hold pending the IRB/consent check.

## 8. Deferred

- **Checking TP53 and other drivers in RNA-seq** (expressed mutations as an independent test). Benched
  2026-12-04: it needs the total RNA-seq pipeline, which is not finished, and RNA-level calls are harder to interpret.
