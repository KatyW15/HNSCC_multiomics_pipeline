// HPV_PREPARE_HOST_REF — one-time host reference for VIRUSBreakend (HPV_DETECTION, WGS branch).
// Copies the GATK GRCh38 fasta the CRAMs were written with (+ .fai/.dict, bwa index under GRIDSS's names) and
// builds an htslib md5 reference cache, so VIRUSBreakend's htslib tools can read sarek's CRAMs.
// Logic: bin/hpv_prepare_host_ref.sh. Skipped when --virusbreakend_host_ref points at a folder this process
// made in an earlier run (keep one per reference to avoid redoing it every batch).

process HPV_PREPARE_HOST_REF {
    tag "${fasta.name}"
    label 'process_low'
    container 'gridss/gridss:2.13.2'

    input:
    path fasta
    path fai
    path dict
    path bwa_index      // folder with a bwa index of fasta (any prefix), or [] to build one (~1.5 h)

    output:
    path 'virusbreakend_host_ref', emit: host_ref

    script:
    def bwa = bwa_index ? "--bwa-index ${bwa_index}" : ''
    """
    hpv_prepare_host_ref.sh --fasta ${fasta} --fai ${fai} --dict ${dict} ${bwa} --out virusbreakend_host_ref
    """

    stub:
    """
    mkdir -p virusbreakend_host_ref/ref_cache
    echo ${fasta.name} > virusbreakend_host_ref/fasta_name
    """
}
