# circRNA biogenesis genes: review decisions (2026-12-04)

The list itself (22 genes, with function, expected effect of loss, evidence, tissue notes and citations) is
`../circrna_biogenesis_genes.csv`. It is used both here (WGS summary table) and in the RNA-seq analysis.

Decisions made during the review:
- **YTHDC1 added.** It is the nuclear m6A reader that, with METTL3, directs back-splicing (Di Timoteo et al. 2020), and it
  exports m6A-modified circRNAs (Chen et al. 2019).
- **ALKBH5 kept.** It removes m6A from specific circRNAs in several cancers: circFOXP1 (Wang et al. 2024),
  circNRIP1 (Ji et al. 2023) and circ_0032649 (Tang et al. 2026).
- **Tissue-restricted genes kept** (RBM20, NOVA2, ESRP1). The CSV records where each was shown ("shown in heart"), not
  that it acts only there.
- **Export genes kept** (DDX39A/B, YTHDC1). Where circRNAs sit in the cell matters for the project.
- **Mutation rule.** Every somatic non-synonymous mutation counts, including splice-site mutations, with no OncoKB
  filter. Deep deletions and amplifications also count.

Citation check:
- Confirmed against PubMed/Crossref on 2026-12-04: every row with a PMID or DOI.
- Cited from memory (landmark papers, check before a manuscript): Conn 2015, Errichelli 2017, Ashwal-Fluss 2014,
  Khan 2016, Ivanov 2015, Rybak-Wolf 2015, Aktas 2017, Liu 2019, Huang 2018.
  - Huang 2018 (Genes Dev 32:639-644) was confirmed, but without a PMID.
