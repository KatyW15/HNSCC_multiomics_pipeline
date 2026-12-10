// HPV_DETECTION — HPV status, type, load and integration (WGS), HPV linear transcripts + HPV circRNAs (RNA).
// See pipeline_architecture.md §3.
//
// WGS branch (built 2026-12-08 from the batch1_final prototype, notes/sarek/hpv_detection/):
//
//   sarek markduplicates CRAMs (WGS_ADAPTER, tumor AND normal)
//        │
//        ├─ HPV_PREPARE_HOST_REF  (once: GATK GRCh38 copy + bwa index + htslib md5 cache;
//        │                         skipped with --virusbreakend_host_ref)
//        ▼
//   VIRUSBREAKEND  (per CRAM: Kraken2 viral detection -> viral load/coverage, integration breakpoints)
//        ▼
//   HPV_WGS_TABLES (cohort: HPV category per sample, WGS vs clinical call per patient, integrations,
//                   other viruses)  -> tables/main/hpv_by_patient.csv
//                                      tables/supplemental/hpv_by_sample.csv, hpv_other_viruses.csv
//
// Decision rules (bin/hpv_wgs_tables.R, params in nextflow.config): HPV copies per cell
// >= --hpv_high_copies (5) HPV+ (high), >= --hpv_min_copies (1.5) HPV+ (low), below that trace;
// integrations kept with >= --hpv_int_min_support (5) fragments and host MAPQ >= --hpv_int_min_mapq (30).
//
// RNA branches — TODO:
// - pull unmapped/soft-clipped reads from RNASEQ_ADAPTER and CIRCRNASEQ
// - realign to assets/hpv_reference/hpv_panel.fa (HPV16, HPV18, other high-risk genotypes)
// - linear HPV transcript quantification (E6/E7 etc.) -> cross-check against clinical hpv_status and the
//   WGS call (confirms the HPV+ (low) tumors)
// - HPV circRNA detection: vircircRNA + CIRI2 ensemble against a padded/duplicated HPV reference
//   (DOI: 10.1099/mgen.0.000848)

include { HPV_PREPARE_HOST_REF } from '../../../modules/local/hpv/hpv_prepare_host_ref'
include { VIRUSBREAKEND        } from '../../../modules/local/hpv/virusbreakend'
include { HPV_WGS_TABLES       } from '../../../modules/local/hpv/hpv_wgs_tables'

workflow HPV_DETECTION {
    take:
    rnaseq_unmapped       // TODO (RNA branch)
    circrnaseq_unmapped   // TODO (RNA branch)
    wgs_crams             // [meta, cram, crai, cram_stats, mosdepth_summary] from WGS_ADAPTER.out.markdup_crams

    main:
    // ---- WGS branch: VIRUSBreakend -------------------------------------------------------------------------
    if (!params.virusbreakend_db) error "HPV_DETECTION: --virusbreakend_db is required for the WGS branch (virusbreakenddb_20210401 folder; see docs/usage.md)"
    ch_db = Channel.value(file(params.virusbreakend_db, checkIfExists: true))

    if (params.virusbreakend_host_ref) {
        ch_host_ref = Channel.value(file(params.virusbreakend_host_ref, checkIfExists: true))
    } else {
        if (!params.wgs_fasta) error "HPV_DETECTION: give --virusbreakend_host_ref (prepared folder) or --wgs_fasta (the GATK GRCh38 fasta sarek wrote the CRAMs with)"
        def fasta = file(params.wgs_fasta, checkIfExists: true)
        def fai   = file("${params.wgs_fasta}.fai", checkIfExists: true)
        def dict  = file(params.wgs_fasta.replaceFirst(/\.(fa|fasta)$/, '.dict'), checkIfExists: true)
        def bwa   = params.wgs_bwa_index ? file(params.wgs_bwa_index, checkIfExists: true) : []
        HPV_PREPARE_HOST_REF(fasta, fai, dict, bwa)
        ch_host_ref = HPV_PREPARE_HOST_REF.out.host_ref.first()
    }

    VIRUSBREAKEND(wgs_crams, ch_host_ref, ch_db)
    HPV_WGS_TABLES(VIRUSBREAKEND.out.tables.flatten().collect())

    emit:
    wgs_vcf           = VIRUSBREAKEND.out.vcf               // [meta, vcf, summary]
    wgs_main_table    = HPV_WGS_TABLES.out.main             // tables/main/hpv_by_patient.csv
    wgs_supplemental  = HPV_WGS_TABLES.out.supplemental     // tables/supplemental/hpv_*.csv
    wgs_cohort        = HPV_WGS_TABLES.out.cohort           // hpv_summary / hpv_integrations / all_viruses tsv
    linear_quant      = Channel.empty()                     // TODO (RNA branch)
    circrna_calls     = Channel.empty()                     // TODO (RNA branch)
    integration_sites = HPV_WGS_TABLES.out.cohort.flatten().filter { it.name == 'hpv_integrations.tsv' }
}
