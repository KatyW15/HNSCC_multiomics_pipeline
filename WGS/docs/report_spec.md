# WGS results report: specification (draft 2026-12-01)

Goal: per-patient genomic features that circRNA expression can be correlated against (e.g. "do high-TMB tumors express
circRNA X?"), plus variant-level tables for lookup. Reference run: `1_WGS/batch1_final`. Nothing here is built yet.

Outputs:
1. `wgs_summary.tsv`: one row per patient
2. `somatic_variants.tsv`: one row per somatic variant per tumor
3. `germline_variants.tsv`: one row per reportable germline variant per patient
4. Figures: driver oncoprint (main) + supporting figures incl. a TCGA Fig. 1b-style CN heatmap

---

## 1. `wgs_summary.tsv` (one row per patient)

| Group | Column | Definition / source | Status |
|---|---|---|---|
| ID | `patient`, `tumor_id`, `normal_id` | samplesheet (batch1_final) | ready |
| QC | `tumor_cov`, `normal_cov`, `qc_flag` | mosdepth / post_sarek_qc | ready |
| HPV | `hpv_status_wgs` | VIRUSBreakend, tumor | needs HPV run on batch1_final |
| | `hpv_type` | top HPV genotype (e.g. HPV16) | " |
| | `hpv_load` | viral coverage / host mean coverage (≈ viral copies per haploid genome) | " |
| | `hpv_integration` | integrated / episomal / not detected (episomal = HPV+ with no integration breakpoints) | " |
| | `hpv_n_integration_sites`, `hpv_integration_genes` | breakpoints; host genes hit or nearest | " |
| | `hpv_clinical`, `hpv_concordant` | clinical p16/HPV from master samplesheet; WGS vs clinical agree? | ready |
| Purity/ploidy | `purity`, `ploidy`, `cn_source` | ASCAT refit if plausible, otherwise CNVkit (`cn_source` records which) | ASCAT refit pending |
| | `wgd` | whole-genome doubling (ploidy > ~2.7 or major-CN ≥2 over >50% of genome) | " |
| TMB | `tmb_genome`, `genome_mb` | all somatic SNV+MNV+indel on chr1-22,X / callable Mb: sarek calling intervals (2,900 Mb) where tumor >= 10x and normal >= 6x, from the mosdepth 500 bp windows (`callable_mb.tsv`; 14x/8x column kept for comparison) | ready: `wgs_figures/callable_mb.py`, run by figure_inputs.sbatch |
| | `tmb_coding` | non-synonymous coding SNV+indel / coding Mb (same definition as maftools `tcgaCompare`) | ready |
| | `n_snv`, `n_indel`, `consensus_rule` | counts and the rule used (currently M2∩S2; planned ≥2 of M2/S2/MuSE for SNVs) | MuSE pinned |
| CNA burden | `fga` | fraction of genome with CN ≠ ploidy baseline | ready |
| | `loh_frac` | fraction of genome with LOH (needs allele-specific CN, so ASCAT) | ASCAT refit |
| | `arm_3q_gain`, `arm_9p_loss`, … | key HNSCC arm events | ready: `tables/cn_arm_calls.tsv` (wgs_figures.R figure 13) |
| Drivers | one column per gene: TP53, CDKN2A, PIK3CA, FAT1, NOTCH1, KMT2D, CASP8, HRAS, NSD1, TRAF3, CYLD, PTEN, EGFR, CCND1, … (tier 1-2 of `wgs_figures/hnscc_drivers.tsv`) | value = `mut` / `amp` / `homdel` (combinations joined by `;`; `mut;loh` once ASCAT refit) / empty; only driver events: OncoKB Oncogenic/Likely Oncogenic, or truncating in a driver-list TSG with no OncoKB verdict | ready: `oncokb/drivers_per_patient.tsv` (`oncokb/oncokb.sbatch`) |
| | `n_oncogenic_drivers` | genes on the full driver list with a driver event (`n_oncogenic_events_all` counts any gene) | " |
| circRNA biogenesis | `circ_biogenesis_altered`, `circ_biogenesis_genes` | any somatic non-synonymous mutation (every non-synonymous class incl. splice site; no OncoKB filter), deep deletion or amplification in a gene of `../circrna_biogenesis_genes.csv` (22 genes; Y/N + gene list with event type) | gene list reviewed 2026-12-04 |
| HRD | `hr_status` | CHORD `hr_status`: HR_deficient / HR_proficient / cannot_be_determined (<100 indels, or MSI). Probabilities and BRCA1/2 type stay in `chord/chord_predictions.tsv` | script ready: `chord_hrd/chord_hrd.sbatch` |
| MSI | `msi_score`, `msi_status` | MSIsensor-pro, paired mode (% unstable sites); status rule below ("MSI threshold") | done: msisensorpro/msisensorpro_pairs.sbatch (2026-12-10) |
| Signatures | `sbs2_13_apobec`, `sbs4_smoking`, `sbs1_5_clock` | MutationalPatterns refit (already in wgs_figures.R) | ready |

Use for correlation: continuous values (log TMB, FGA, purity, signature fractions) and binary features carried by ≥ ~5
tumors. Purity and HPV are covariates in every model. MSI, HRD, circRNA biogenesis and germline are descriptive.

## 2. `somatic_variants.tsv` (one row per variant per tumor)

Long format, MAF-like. Two versions: `somatic_variants_all.tsv` (every consensus call) and
`somatic_variants_coding.tsv` (coding non-synonymous + splice).

| Column | Source |
|---|---|
| `patient`, `tumor_id`, `hpv_status` | samplesheet / summary |
| `chrom`, `pos`, `ref`, `alt`, `variant_type` (SNV/MNV/INS/DEL) | consensus VCF |
| `gene`, `consequence`, `impact`, `transcript` (MANE Select), `exon`, `hgvsc`, `hgvsp` | VEP CSQ (HGVS filled after `--vep_include_fasta`) |
| `t_depth`, `t_alt_count`, `vaf`, `n_depth`, `n_vaf` | Mutect2 FORMAT (AD/DP) |
| `callers`, `n_callers` | consensus step (Mutect2, Strelka2, later MuSE) |
| `gnomad_af`, `clinvar`, `cosmic_id` (`Existing_variation`) | VEP |
| `oncokb_oncogenic`, `oncokb_level`, `oncokb_effect`, `oncokb_gene` | `oncokb/oncokb_mutations.tsv` (coding + splice + TERT promoter) |
| `driver_tier`, `circ_biogenesis_gene` | hnscc_drivers.tsv / ../circrna_biogenesis_genes.csv |
| `total_cn`, `minor_cn`, `loh` at the locus | ASCAT refit / CNVkit |

## 3. `germline_variants.tsv` (one row per reportable variant per patient)

**Check IRB/consent terms for germline findings and return of results before sharing this table.**

Source: Strelka germline calls on the normals (sarek runs Strelka germline on normal samples when `strelka` is in
`--tools`; **check that these VCFs exist in batch1_final**). No HaplotypeCaller/DeepVariant in this run.
VEP ran with `--filter_common`, so common variants are already removed.

Reportable variants:
- genes in a cancer-predisposition panel (Huang et al. 2018 Cell, 152 genes; plus ACMG SF list), the HNSCC driver list
  and the circRNA biogenesis list, and
- ClinVar pathogenic/likely pathogenic, or predicted LoF (stop/frameshift/canonical splice) with gnomAD AF < 0.1%.

| Column | Source |
|---|---|
| `patient`, `normal_id` | |
| `chrom`, `pos`, `ref`, `alt`, `gene`, `consequence`, `hgvsc`, `hgvsp`, `transcript` | VEP |
| `genotype`, `n_depth`, `n_vaf` | Strelka germline FORMAT |
| `t_vaf`, `second_hit` | tumor VAF at the site and LOH from ASCAT (germline het + somatic LOH or second mutation = second hit) |
| `gnomad_af`, `clinvar_sig`, `clinvar_review` | VEP; review stars need a ClinVar VCF as a VEP `--custom` source (not in the cache) |
| `panel` | CPG / ACMG SF / HNSCC driver / circ biogenesis |

- 2026-12-18 BUILT: `wgs_report/germline_table.R` (+ `wgs_report/panels/`). Panels: ACMG SF v3.2 (81 genes, Miller
  et al. Genet Med 2023) and Genomics England PanelApp "Adult solid tumours cancer susceptibility" v2.40, green
  genes only (82) - used instead of Huang et al. 2018, whose list is only in a supplementary spreadsheet.
  `second_hit` dropped: it needs ASCAT LOH, and only 4 of 30 tumors have a plausible ASCAT fit; the tumor VAF at
  the site is reported instead. Added flags: `tumor_support` (reads for the variant in the matched tumor),
  `n_patients` (how many unrelated patients in the cohort carry it), `common_in_gnomad`, `normal_vaf_ok`.
- 2026-12-18 RESULT (batch1_final): 91 variants in 28/30 patients, but only 6 have any tumor support (all the same
  common HFE p.C282Y) and 27 have none at >= 10x tumor coverage; FANCD2 c.1278+3_1278+6del appears in 14/30
  unrelated patients at gnomAD AF 1e-5. Reported in full with the flags, and the write-up states that rare/LoF
  germline calls on these normals (median depth 16x) are mostly false positives - a candidate list, not findings.

## 4. Figures

- **Main figure: driver oncoprint** (`01_oncoplot_drivers` from `wgs_figures/wgs_figures.R`, the one shown at the
  2026-11-19 lab meeting): HNSCC driver mutations plus CNVkit amplifications/deep deletions per patient, grouped by HPV,
  TMB bar on top. Regenerate on batch1_final (with OncoKB-filtered drivers and the ASCAT-refit CN once available).
- **Supporting figures** (from wgs_figures.R, numbered 01-20 since 2026-12-15): figure `02` every gene with an OncoKB oncogenic mutation (added 2026-12-16; driver list or not), `02b` top-mutated genes with no driver filter, TMB by HPV, signature exposures, CN frequency
  plot, purity/ploidy, HPV integration map, plus the CN heatmap below.
- **Supporting: clustered CN heatmap modelled on TCGA HNSCC 2015 (Nature 517:576) Fig. 1b** (copy in `wgs_report/`). It is not an
  oncoprint: it is a genome-wide copy-number heatmap, with chromosomes 1-22, X running down the side, one column per
  tumor, blue-white-red log2 ratio, and tumors hierarchically clustered by copy number (dendrogram on top).
  Tracks underneath: CN cluster, HPV status, and mutation present/absent for TP53, PIK3CA, HRAS and CASP8.
  (TCGA's last track, OncoSign class, is left out because OncoSign was dropped.)
  Plan: ComplexHeatmap, 1 Mb bins of purity-corrected CN (ASCAT refit) or CNVkit log2, built on the existing
  `07_cn_heatmap` binning, which already has tumors as rows. Turn it on its side, cluster, and add the tracks.
  Optional extra tracks: CDKN2A/9p21 loss, CCND1 amp, TMB bar, purity. Fig. 1a (comparison with LUSC/CESC) has
  no equivalent here.
  **Ready (2026-12-03): `14_cn_heatmap_clustered` (figure `07c` before the 2026-12-15 renumbering) in wgs_figures.R.** CN = CNVkit for every tumor (cn=cnvkit, the
  default since 2026-12-03, so all tumors share one scale). Ward clustering (Euclidean) of autosomal 1 Mb bins clipped
  to +-1; chrX shown, not clustered. k: `cn_k=auto` picks the k (2-6) most stable when 20% of tumors are left out
  (200 resamples, adjusted Rand index), among k with no cluster < max(3, 10%) (`cn_k_selection.tsv`). Tracks: CN
  cluster, HPV, non-syn mutation TP53/PIK3CA/HRAS/CASP8 (gene left out and named in the title if no tumor has it),
  CDKN2A (mutation / deep deletion), CCND1 amplification, coding TMB. Underneath: per-cluster features (n, HPV,
  median fraction genome altered, arm events in >= 50% of the cluster and >= 25 points above the other tumors).
  Tables: `cn_clusters.tsv`, `cn_cluster_features.tsv`, `cn_cluster_arm_frequency.tsv`, `cn_arm_calls.tsv`
  (per-patient arm gain/loss: source for the summary table's `arm_3q_gain`, `arm_9p_loss` ...), `cn_bins_1mb.tsv`.
  tnfix test: `wgs_report/cn_heatmap_test_tnfix_2026-12-03/` (k = 3; silhouette <= 0.17 for every k, so the
  structure is weak; C1 is defined by losses of GC-rich chromosomes 16/17/19/21/22, possibly a CNVkit GC artefact).

## MSI threshold (literature check 2026-12-09; decided 2026-12-10)
- MSIsensor-pro publishes **no** MSI-high cutoff (FAQ: cut-off differs by panel; "MSI is a continuous value").
- Cutoffs in use are for exome/panel data: MSIsensor 3.5 (original paper, TCGA exome); MSK-IMPACT panel MSIsensor
  >= 10 MSI-H, 3-10 indeterminate, < 3 MSS (Middha 2017, validated against PCR/IHC); MSIsensor2 20; MANTIS 0.4.
- WGS: Anthony & Seoighe 2024 (Brief Bioinform bbae390) benchmarked on 321 TCGA WGS pairs with PCR truth. MSIsensor-pro
  at cutoff 10 found 1 of 84 MSI-H tumors (recall 0.01): WGS scores run far lower than exome scores, so exome/panel
  cutoffs do not transfer; optimal cutoffs were "very low and dataset-specific". No validated WGS cutoff exists.
- Expected prevalence in HNSCC: ~1-3% (TCGA HNSC 6/505 = 1.2%, Bonneville 2017), i.e. 0 or 1 of our 30 tumors.
- Plan: report `msi_score` as a continuous value; call `msi_status` = MSI-H only for a clear outlier that also has
  independent MMR-deficiency evidence: high indel burden in homopolymers/repeats, MMR indel/SBS signatures
  (ID2/ID7, SBS6/15/20/26/44), or MMR gene (MLH1/MSH2/MSH6/PMS2) inactivation. Others MSS; borderline = "indeterminate".
  CHORD already reports MSI tumors as cannot_be_determined, so the two must agree.
- Decision (2026-12-10, batch1_final): all 30 tumors called MSS. Scores 0.00-0.36% (median 0.03%), no outlier;
  top tumor 0.36% with 312 consensus indels (max in cohort 389). No MMR gene check (user's call). Report
  `msi_score` continuous, `msi_status` = MSS. Plot: msisensorpro/results_batch1_final_2026-12-10/.
- 2026-12-16: `msi_status` is written in the summary and in S18 as MSS / MSI-H with a 10% guard cutoff (no
  validated WGS cutoff exists, so the guard only catches a gross outlier; the MMR-evidence check above still
  decides a real MSI-H call). All 30 batch-1 tumors are MSS.

## Limitations
`limitations_and_qc.md`: sequencing QC, GC bias and its consequences (TP53 under-covered: missing TP53 calls are a
sensitivity problem), per-gene detectability (from coverage_qc `cds_pair_gene.tsv`), caller/CN/annotation caveats.
Rule since 2026-12-15: show a driver gene as "low coverage" (not wild type) where fewer than 50% of its coding bases
are callable in that tumor (tumor >= 10x, normal >= 6x) and no driver mutation was found. The same mask is applied to
figures 02 (OncoKB oncogenic genes) and 02b (top mutated genes) for the genes coverage_qc has profiled.
(Changed 2026-12-15: rule is now < 50% of coding bases callable at tumor >= 10x / normal >= 6x, with no driver mutation found.)

**Low-support mutations (decided 2026-12-09).** A coding mutation the consensus misses but the data weakly support
(>= 2 tumor alt reads, none in the normal, not germline P72R; from reads or a single caller) is its own category:
`mut (low support)` in the summary table driver columns (`oncokb_post.R lowsupport=`, plus
`n_driver_genes_low_support`), a "Low support" mark in the oncoprint and the figure 13 tracks (`wgs_figures.R lowsupport=`).
Never counted as altered (left out of the % altered), in n_oncogenic_drivers, TMB or signatures. Source:
`tp53_check` `<batch>_tp53_low_support.tsv` (TP53 only so far; batch1_final: 6 tumors). Confirm in RNA-seq where possible.

## Pending inputs (also in batch1_final_TODO.md)
- [x] CHORD script: `chord_hrd/chord_hrd.R` (2026-12-01; tnfix test: 20 HR-proficient, 10 cannot_be_determined (<100 indels), max p_hrd 0.03)
- [ ] MSIsensor-pro: in the MuSE run (`--tools muse,msisensorpro`). iGenomes' GATK.GRCh38 scan list is GRCh37 (0 sites,
      run aborted 2026-12-09), so the list is built by setup module `msisensorpro` and passed with `--msisensorpro_scan`
- [x] OncoKB annotation: `oncokb/` (2026-12-02; tnfix test: 19/30 tumors with >=1 driver event; CDKN2A 7, NOTCH1 5, PIK3CA 5)
- [x] ClinVar VCF (2026-12-08): setup module `clinvar` in Alpine_setup_postSarek.sh downloads the newest NCBI release
      (md5-checked, chr names, indexed) to `$CLINVAR_VCF` (hnscc_env.sh); release in `version.txt`. Local test: 20261129,
      4,621,424 records, BRCA1 c.5266dupC = Pathogenic/expert panel. Apply with VEP `--custom` or `bcftools annotate -a`
      (`-c INFO/CLNSIG,INFO/CLNREVSTAT`) on the Strelka germline VCFs when the germline table is built.
- [ ] Confirm Strelka germline VCFs for normals in batch1_final
- [x] Callable-Mb denominator: `wgs_figures/callable_mb.py` (2026-12-03; synthetic test exact; real data on the batch1_final figure_inputs run)
- [x] TCGA Fig. 1b-style clustered CN heatmap: `14_cn_heatmap_clustered` (2026-12-03; tnfix test, 3 clusters, cluster vs HPV Fisher p = 0.04)
- [x] circRNA biogenesis gene list reviewed (2026-12-04): `../circrna_biogenesis_genes.csv` (22 genes with function, evidence, citations). Same list to be used in the RNA-seq analysis
