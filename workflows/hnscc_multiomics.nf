// Top-level orchestrator — see pipeline_architecture.md §2 for the full
// design (per-modality channel branching, missing-modality tolerance,
// map-based joins in INTEGRATION rather than strict Nextflow channel joins).
//
// Not yet implemented: each commented `include` below is a placeholder for a
// subworkflow that still needs to be built. See pipeline_architecture.md §3
// (implementation order: INPUT_CHECK -> RNASEQ_ADAPTER/WGS_ADAPTER ->
// CIRCRNASEQ -> HPV_DETECTION -> SMRNASEQ_ADAPTER -> INTEGRATION).
// The three *_ADAPTER subworkflows ingest Stage 1 nf-core output dirs
// (sarek, rnaseq, smrnaseq — launched from stage1/).
//
// Built out so far: INPUT_CHECK (full); WGS_ADAPTER (markduplicates CRAMs only)
// + HPV_DETECTION WGS branch (VIRUSBreakend; runs when --sarek_results is given);
// CIRCRNASEQ (structure + module/bin
// scaffolds — the bespoke bin/circrna_*.R|py steps still `stop()`; runnable
// end to end only with `-stub-run`). Its `chimeric_junctions` input comes from
// RNASEQ_ADAPTER, which is still stubbed — an empty channel is passed until
// that arm is wired (CIRCRNA_COVALIDATE tolerates it, writing NA).

include { INPUT_CHECK } from '../subworkflows/local/input_check'
include { WGS_ADAPTER     } from '../subworkflows/local/1_WGS'
// include { RNASEQ_ADAPTER  } from '../subworkflows/local/2_totalRNAseq'
include { CIRCRNASEQ         } from '../subworkflows/local/3_circRNAseq'
// include { SMRNASEQ_ADAPTER } from '../subworkflows/local/4_smRNAseq'
include { HPV_DETECTION   } from '../subworkflows/local/hpv_detection'
// include { INTEGRATION     } from '../subworkflows/local/integration'
// include { REPORTING       } from '../subworkflows/local/reporting'

workflow HNSCC_MULTIOMICS {

    main:
    if (!params.samplesheet) {
        error "Missing required parameter --samplesheet (see docs/usage.md)"
    }

    log.warn "HNSCC_MULTIOMICS: INPUT_CHECK, CIRCRNASEQ and the HPV_DETECTION WGS branch wired in; other downstream subworkflows still stubbed."

    INPUT_CHECK(params.samplesheet)

    // RNASEQ_ADAPTER(INPUT_CHECK.out.rnaseq, params.rnaseq_results)

    // circRNA arm — chimeric junctions come from RNASEQ_ADAPTER once it exists;
    // empty channel until then (CIRCRNA_COVALIDATE handles the absence).
    // --skip_circrnaseq runs the other arms without the circRNA references.
    if (!params.skip_circrnaseq) {
        ch_chimeric_junctions = Channel.empty()   // TODO: RNASEQ_ADAPTER.out.chimeric_junctions
        CIRCRNASEQ(INPUT_CHECK.out.circrnaseq, ch_chimeric_junctions)
    }

    // WGS arm (after Stage 1b sarek): HPV detection on sarek's markduplicates CRAMs.
    // Main table -> tables/main/hpv_by_patient.csv; supplemental -> tables/supplemental/
    if (params.sarek_results) {
        WGS_ADAPTER(INPUT_CHECK.out.wgs, params.sarek_results)
        // RNA branches of HPV_DETECTION are TODO (RNASEQ_ADAPTER.out.unmapped, CIRCRNASEQ.out.unmapped)
        HPV_DETECTION(Channel.empty(), Channel.empty(), WGS_ADAPTER.out.markdup_crams)
    }

    // TODO:
    // SMRNASEQ_ADAPTER(INPUT_CHECK.out.smrnaseq, params.smrnaseq_results)
    // INTEGRATION(CIRCRNASEQ.out, RNASEQ_ADAPTER.out, SMRNASEQ_ADAPTER.out, WGS_ADAPTER.out, HPV_DETECTION.out)
    //   emits: mae, recurrence_scores, cerna_network, genomic_correlation,
    //          hpv_axis, structure, biomarker_candidates, candidate_registry
    // REPORTING(INTEGRATION.out)
}
