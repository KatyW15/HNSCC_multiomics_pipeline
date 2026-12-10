// VIRUSBREAKEND — viral detection and integration breakpoints on one WGS CRAM (HPV_DETECTION, WGS branch).
// Decided 2026-11-13, validated on batch1_final 2026-12 (pipeline_architecture.md §3 HPV_DETECTION).
// Every tumor AND normal CRAM is run: HPV in a normal is reported (contamination / tumor cells in the normal).
// Input must be sarek's MARKDUPLICATES CRAM (the recalibrated one drops read pairs whose mates are both viral).
// A CRAM with no virus above VIRUSBreakend's minimum (50 reads, 10% genome coverage) is a normal result
// (vb_status no_virus), not a failure. Logic: bin/hpv_virusbreakend_sample.sh.
// Resources: the Kraken2 database is loaded into memory (~54 GB) -> 72 GB; 0.2-2 h per ~22x CRAM at 8 cpus.

process VIRUSBREAKEND {
    tag "${meta.id}"
    label 'process_virusbreakend'
    container 'gridss/gridss:2.13.2'

    publishDir "${params.outdir}/hpv/wgs/virusbreakend/${meta.id}", mode: 'copy', pattern: "${meta.id}.virusbreakend.vcf*"

    input:
    tuple val(meta), path(cram), path(crai), path(cram_stats), path(mosdepth_summary)
    path host_ref       // folder from HPV_PREPARE_HOST_REF
    path db             // virusbreakenddb_20210401 folder

    output:
    tuple val(meta), path("${meta.id}.virusbreakend.vcf"), path("${meta.id}.virusbreakend.vcf.summary.tsv"), emit: vcf
    path "${meta.id}.{hpv_sample.tsv,integrations_raw.tsv,virusbreakend.vcf.summary.tsv}",                    emit: tables

    script:
    """
    hpv_virusbreakend_sample.sh \\
        --id ${meta.id} --patient ${meta.patient_id} --tissue ${meta.tissue} --clinical ${meta.hpv_status} \\
        --cram ${cram} --cram-stats ${cram_stats} --mosdepth ${mosdepth_summary} \\
        --host-ref ${host_ref} --db ${db} --threads ${task.cpus}
    """

    stub:
    """
    printf '##fileformat=VCFv4.2\\n' > ${meta.id}.virusbreakend.vcf
    : > ${meta.id}.virusbreakend.vcf.summary.tsv
    printf 'CHROM\\tPOS\\tALT\\tQUAL\\tFILTER\\tBEALN\\tVF\\tBVF\\n' > ${meta.id}.integrations_raw.tsv
    printf 'sample_id\\tpatient\\ttissue\\tclinical_hpv\\ttotal_reads\\thuman_depth\\tvb_status\\n${meta.id}\\t${meta.patient_id}\\t${meta.tissue}\\t${meta.hpv_status}\\t1000000\\t30\\tno_virus\\n' > ${meta.id}.hpv_sample.tsv
    """
}
