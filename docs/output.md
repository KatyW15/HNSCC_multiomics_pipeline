# Output

Placeholder — expand as each subworkflow is implemented and its outputs
stabilize. Intended structure (see `pipeline_architecture.md` §4):

Results are organised as **main** and **supplemental** tables across all
modules: each module writes its one headline table to `tables/main/` and its
supporting tables to `tables/supplemental/`, named `<module>_<content>.csv`;
working/intermediate files stay under the module's own folder.

```
results/
├── tables/
│   ├── main/
│   │   └── hpv_by_patient.csv          # HPV: clinical vs WGS call, category, type, integrations,
│   │                                   #      normal, other viruses (one row per patient)
│   └── supplemental/
│       ├── hpv_by_sample.csv           # HPV: one row per CRAM, with notes
│       └── hpv_other_viruses.csv       # non-HPV viruses + evidence for manual review
├── multiqc/
├── rnaseq/{alignments,quant,differential_expression}/
├── circrnaseq/
│   ├── reference/                # built indices + normalised circAtlas assets
│   ├── fastqc/  trimgalore/  star/
│   ├── calls/{circexplorer2,ciriquant,find_circ}/   # per-tool BSJ beds
│   ├── consensus/               # per-sample cross-tool consensus (n_tools)
│   ├── annotation/              # circrna_annotated.tsv, circrna_candidates.tsv
│   ├── quantification/          # circRNA_bsj / circRNA_cpm matrices, linear ratio
│   ├── differential_expression/ # paired DESeq2 tables
│   └── qc/                      # rnase_r_efficiency.tsv (+ MultiQC section)
├── hpv/
│   ├── wgs/virusbreakend/<sample>/  # <sample>.virusbreakend.vcf + .summary.tsv
│   ├── wgs/cohort/                  # hpv_summary, hpv_integrations(_all), all_viruses .tsv
│   │                                #   (hpv_summary + hpv_integrations: wgs_figures.R hpv= input)
│   └── {linear_quant,circrna}/      # RNA branches (TODO)
├── smrnaseq/differential_expression/
├── wgs/{somatic_variants,cnv,sv,coverage_qc}/
├── integration/
│   ├── assembled/                # mae.rds + assembled_completeness.tsv
│   ├── recurrence_scores/        # DE tables + commonality columns
│   ├── cerna_network/            # circRNA–miRNA(–mRNA) edges/nodes
│   ├── genomic_correlation/      # circRNA loci/burden vs CNV/SV/TMB/HPV-integration
│   ├── hpv_axis/                 # HPV-derived circRNA specificity, E6/E7 load
│   ├── structure/                # per-modality + iClusterBayes clustering, ARI matrix
│   ├── biomarker/                # nested-CV candidate circRNA panel
│   └── candidate_registry.tsv    # cross-module priority table
└── reports/cohort_report_<run_date>.html
```
