#!/usr/bin/env bash
# Main 100-cell synthetic-genome launcher.

set -Eeuo pipefail
trap 'echo "ERROR: BWA-MEM2 SV and short-indel workflow failed at line ${LINENO}" >&2' ERR

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
CONFIG="${1:-${SCRIPT_DIR}/config_100cell_synthetic_bwamem2.sh}"
# Load once here as well so the final status message sees RESULTS_DIR.
# shellcheck disable=SC1090
source "${CONFIG}"

"${SCRIPT_DIR}/00_check_bwamem2.sh" "${CONFIG}"
"${SCRIPT_DIR}/01_make_samplesheet.sh" "${CONFIG}"
"${SCRIPT_DIR}/02_align_cells.sh" "${CONFIG}"
"${SCRIPT_DIR}/03_build_cohort_bam.sh" "${CONFIG}"
"${SCRIPT_DIR}/04_call_short_indels.sh" "${CONFIG}"
"${SCRIPT_DIR}/05_call_sv_delly.sh" "${CONFIG}"
"${SCRIPT_DIR}/06_make_igv_assets.sh" "${CONFIG}"

echo
echo "100-cell synthetic-genome BWA-MEM2 structural-variant and short-indel workflow completed."
echo "Alignment: BWA-MEM2 -> samtools sort."
echo "Bowtie2 and original BWA-MEM are not run in this package."
echo "Optional Manta: activate the Manta environment and run run_manta_100cell_synthetic.sh afterward."
echo "Cross-validation helper: 08_cross_validate_bwamem2_vs_cpu.sh"
echo "Alignment timing: ${RESULTS_DIR:-results}/timing/bwamem2_alignment_timing.tsv"
