// HPV_WGS_TABLES — cohort HPV tables + results tables from all VIRUSBREAKEND outputs (HPV_DETECTION, WGS branch).
// Logic and decision rules: bin/hpv_wgs_tables.R (base R only).
//
// Published (results organisation: every module's headline table goes to tables/main/, its supporting tables to
// tables/supplemental/, working tables under the module's own folder):
//   tables/main/hpv_by_patient.csv               clinical vs WGS HPV call, category, type, integrations, normal,
//                                                other viruses
//   tables/supplemental/hpv_by_sample.csv        one row per CRAM, with notes
//   tables/supplemental/hpv_other_viruses.csv    non-HPV viruses with the evidence for manual review
//   hpv/wgs/cohort/{hpv_summary,hpv_integrations,hpv_integrations_all,all_viruses}.tsv
//                                                (hpv_summary.tsv + hpv_integrations.tsv: wgs_figures.R hpv= input)

process HPV_WGS_TABLES {
    label 'process_low'
    container 'rocker/r-ver:4.4.1'

    publishDir "${params.outdir}", mode: 'copy', saveAs: { f ->
        f.startsWith('hpv_tables/main/')         ? "tables/main/${file(f).name}" :
        f.startsWith('hpv_tables/supplemental/') ? "tables/supplemental/${file(f).name}" :
        f.startsWith('hpv_tables/cohort/')       ? "hpv/wgs/cohort/${file(f).name}" : null
    }

    input:
    path per_sample, stageAs: 'per_sample/*'   // every *.hpv_sample.tsv / *.integrations_raw.tsv / *.summary.tsv

    output:
    path 'hpv_tables/main/hpv_by_patient.csv', emit: main
    path 'hpv_tables/supplemental/*.csv',      emit: supplemental
    path 'hpv_tables/cohort/*.tsv',            emit: cohort

    script:
    """
    hpv_wgs_tables.R --dir per_sample --outdir hpv_tables \\
        --min_copies ${params.hpv_min_copies} --high_copies ${params.hpv_high_copies} \\
        --int_min_support ${params.hpv_int_min_support} --int_min_mapq ${params.hpv_int_min_mapq}
    """

    stub:
    """
    mkdir -p hpv_tables/main hpv_tables/supplemental hpv_tables/cohort
    echo patient > hpv_tables/main/hpv_by_patient.csv
    echo sample_id > hpv_tables/supplemental/hpv_by_sample.csv
    echo sample_id > hpv_tables/supplemental/hpv_other_viruses.csv
    for t in hpv_summary hpv_integrations hpv_integrations_all all_viruses; do echo sample_id > hpv_tables/cohort/\$t.tsv; done
    """
}
