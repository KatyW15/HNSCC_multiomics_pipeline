#!/bin/bash
# Gathers the key results of one WGS batch into one folder, $BATCH/results/, and packs it for download.
# Run with bash on a login node after every downstream module has finished (squeue -u $USER is empty). It only
# copies files (seconds) and never changes a module's own output; rerunning it refreshes the folder.
#
#   BATCH=/scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2 bash collect_results.sh
#
# Layout (README "Outputs" has the full description):
#   results/
#     README.txt                    what each file is and which module made it
#     MANIFEST.tsv                  file, module, source path, size, rows, date collected
#     tables/main/                  one headline table per module: <module>_<content>.tsv
#     tables/supplemental/          supporting tables per module
#     reports/                      QC and coverage HTML reports
#     variants/                     per tumor: consensus SNV/indel VCF, Manta somatic SVs, CNVkit segments
#     figures/                      empty here: figures are drawn from the downloaded bundles (README "Figures")
# and /scratch/alpine/$USER/transfer/<batch>_results.tgz.
#
# Not copied: CRAMs and sarek's raw caller output (they stay in the sarek folders; README "Outputs" lists where),
# the OncoKB patient key (oncokb/private/, stays on Alpine), and germline data (identifying: kept apart, see README).
# A module that has not run is reported as missing, and the rest is still collected.
set -euo pipefail

BATCH=${BATCH:?set BATCH= to the sarek output folder of the batch, e.g. /scratch/alpine/$USER/HNSCC_analysis/1_WGS/batch2}
BATCH=${BATCH%/}
NAME=$(basename "$BATCH")
RES=$BATCH/results
TRANSFER=${TRANSFER:-/scratch/alpine/$USER/transfer}
[ -d "$BATCH" ] || { echo "ERROR: $BATCH not found"; exit 1; }

rm -rf "$RES.tmp"; mkdir -p "$RES.tmp"/{tables/main,tables/supplemental,reports,variants,figures}
printf 'file\tmodule\tsource\tbytes\trows\tcollected\n' > "$RES.tmp/MANIFEST.tsv"
missing=()

# put <module> <dest (relative to results/)> <source (relative to $BATCH)>
put() {
  local mod=$1 dest=$2 src=$BATCH/$3
  if [ ! -s "$src" ]; then missing+=("$mod: $3"); return 0; fi
  mkdir -p "$(dirname "$RES.tmp/$dest")"
  cp -p "$src" "$RES.tmp/$dest"
  local rows=""; case "$dest" in *.tsv|*.csv) rows=$(($(wc -l < "$src") - 1));; esac
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$dest" "$mod" "$3" "$(wc -c < "$src" | tr -d ' ')" "$rows" "$(date +%F)" >> "$RES.tmp/MANIFEST.tsv"
}

# ---------------------------------------------------------------- headline tables (one per module)
put qc            tables/main/qc_by_sample.tsv                  qc/report/flags/qc_summary.tsv
put tn_check      tables/main/tn_check_by_patient.tsv           "tn_check/${NAME}_tn_check.tsv"
put coverage_qc   tables/main/coverage_by_sample.tsv            qc/coverage_qc/coverage_qc_metrics.tsv
put consensus     tables/main/consensus_by_pair.tsv             "consensus/${NAME}_consensus_summary.tsv"
put msi           tables/main/msi_by_pair.tsv                   msisensorpro/msisensorpro_summary.tsv
put hpv           tables/main/hpv_by_sample.tsv                 hpv/hpv_summary.tsv
put tp53          tables/main/tp53_by_pair.tsv                  "tp53_check/${NAME}_tp53_summary.tsv"
put oncokb        tables/main/oncokb_drivers_by_patient.tsv     oncokb/drivers_per_patient.tsv
put chord         tables/main/chord_hrd_by_patient.tsv          chord/chord_predictions.tsv

# ---------------------------------------------------------------- supporting tables
put coverage_qc   tables/supplemental/coverage_driver_genes_by_pair.tsv   qc/coverage_qc/cds_pair_gene.tsv
put coverage_qc   tables/supplemental/coverage_pairs.tsv                  qc/coverage_qc/coverage_qc_pairs.tsv
put consensus     tables/supplemental/consensus_all_calls.tsv.gz          "consensus/${NAME}_calls.tsv.gz"
put hpv           tables/supplemental/hpv_integrations.tsv                hpv/hpv_integrations.tsv
put hpv           tables/supplemental/hpv_all_viruses.tsv                 hpv/all_viruses.tsv
put tp53          tables/supplemental/tp53_low_support.tsv                "tp53_check/${NAME}_tp53_low_support.tsv"
put tp53          tables/supplemental/tp53_caller_records.tsv             "tp53_check/${NAME}_tp53_callers.tsv"
put tp53          tables/supplemental/tp53_pileup.tsv                     "tp53_check/${NAME}_tp53_pileup.tsv"
put oncokb        tables/supplemental/oncokb_driver_events.tsv            oncokb/driver_events.tsv
put oncokb        tables/supplemental/oncokb_mutations.tsv                oncokb/oncokb_mutations.tsv
put oncokb        tables/supplemental/oncokb_cna.tsv                      oncokb/oncokb_cna.tsv
put oncokb        tables/supplemental/oncokb_version.tsv                  oncokb/oncokb_version.tsv
put chord         tables/supplemental/chord_mutation_contexts.tsv         chord/chord_contexts.tsv
put chord         tables/supplemental/chord_sv_classes.tsv                chord/chord_sv_classes.tsv
put tmb           tables/supplemental/tmb_callable_mb_by_pair.tsv         figure_inputs/callable_mb.tsv

# ---------------------------------------------------------------- reports
put qc            reports/qc_report.html                    "qc/report/${NAME}_qc_report.html"
put coverage_qc   reports/coverage_qc_report.html           qc/coverage_qc/coverage_qc_report.html
put sarek         reports/sarek_multiqc_report.html         multiqc/multiqc_report.html

# ---------------------------------------------------------------- per-tumor variant files
for d in "$BATCH"/consensus/*_vs_*/; do
  [ -d "$d" ] || continue
  P=$(basename "$d"); T=${P%%_vs_*}
  put consensus variants/$P/$P.consensus.vcf.gz            consensus/$P/$P.consensus.vcf.gz
  put consensus variants/$P/$P.consensus.vcf.gz.tbi        consensus/$P/$P.consensus.vcf.gz.tbi
  put sarek     variants/$P/$P.manta.somatic_sv.vcf.gz     variant_calling/manta/$P/$P.manta.somatic_sv.vcf.gz
  put sarek     variants/$P/$T.cnvkit.cns                  variant_calling/cnvkit/$P/$T.cns
done

cat > "$RES.tmp/README.txt" <<EOF
WGS results for $NAME, collected $(date +%F) by WGS/collect_results.sh from $BATCH.
Each file was copied from the module folder listed in MANIFEST.tsv; the module folders keep the full output.

tables/main/          one headline table per module
  qc_by_sample                QC grades and metrics per sample (pass/warn/fail are caveats; no sample is excluded)
  tn_check_by_patient         tumor/normal label check from allelic imbalance (no pair should be SWAPPED)
  coverage_by_sample          coverage, GC bias and callability per sample
  consensus_by_pair           somatic call counts per pair (SNVs >= 2 of Mutect2/Strelka2/MuSE; indels Mutect2 + Strelka2)
  msi_by_pair                 MSIsensor-pro score (% unstable sites; reported as a continuous value)
  hpv_by_sample               VIRUSBreakend per CRAM: HPV type, reads, copies per cell
  tp53_by_pair                TP53 read-level check and verdict per pair
  oncokb_drivers_by_patient   OncoKB driver genes per patient, incl. "low coverage" and low-support cells
  chord_hrd_by_patient        CHORD homologous-recombination deficiency call
tables/supplemental/  supporting detail (all consensus calls, HPV integrations, OncoKB annotations, ...)
reports/              QC report, coverage report, sarek's MultiQC report
variants/<pair>/      consensus SNV/indel VCF (VEP-annotated), Manta somatic SVs, CNVkit copy-number segments
figures/              empty: figures and the HPV results table are drawn from the downloaded bundles (README "Figures")

Not here: CRAMs and raw caller output (sarek folders: preprocessing/, variant_calling/, annotation/), the OncoKB
patient key (oncokb/private/, stays on Alpine), germline data (identifying; kept apart, never shared without IRB check).
EOF

if [ ${#missing[@]} -gt 0 ]; then
  { echo; echo "MISSING when collected (module not run yet, or failed):"; printf "  %s\n" ${missing[@]+"${missing[@]}"}; } >> "$RES.tmp/README.txt"
fi

rm -rf "$RES"; mv "$RES.tmp" "$RES"
mkdir -p "$TRANSFER"
tar czf "$TRANSFER/${NAME}_results.tgz" -C "$BATCH" results
n_files=$(($(wc -l < "$RES/MANIFEST.tsv") - 1))
echo "collected $n_files files into $RES"
echo "download: $TRANSFER/${NAME}_results.tgz ($(du -h "$TRANSFER/${NAME}_results.tgz" | cut -f1))"
if [ ${#missing[@]} -gt 0 ]; then
  echo "missing (${#missing[@]}):"; printf "  %s\n" ${missing[@]+"${missing[@]}"}
fi
