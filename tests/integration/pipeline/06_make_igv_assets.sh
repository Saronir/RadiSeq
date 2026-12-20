#!/usr/bin/env bash

set -Eeuo pipefail
trap 'echo "ERROR: BWA-MEM2 SV/indel IGV asset generation failed at line ${LINENO}" >&2' ERR

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=lib/common.sh
source "${SCRIPT_DIR}/lib/common.sh"
load_config "${1:-${SCRIPT_DIR}/config_100cell_synthetic_bwamem2.sh}"

require_program python3
require_file "${REF}"

COHORT_BAM="${RESULTS_DIR}/cohort/cohort.bwamem2.merged.bam"
BAM_LIST="${RESULTS_DIR}/bwamem2_bams.list"
INDEL_PREFIX="${RESULTS_DIR}/indels/cohort.bwamem2.short_indels"
SV_VCF="${RESULTS_DIR}/sv/cohort.delly.sv_only.vcf.gz"
IGV_DIR="${RESULTS_DIR}/igv_sv_indel_bwamem2"

case "${IGV_INDEL_TIER}" in
    one_read) INDEL_VCF="${INDEL_PREFIX}.one_read.vcf.gz" ;;
    two_read) INDEL_VCF="${INDEL_PREFIX}.two_read.vcf.gz" ;;
    three_read_q30) INDEL_VCF="${INDEL_PREFIX}.three_read_q30.vcf.gz" ;;
    high_confidence_10x) INDEL_VCF="${INDEL_PREFIX}.high_confidence_10x.vcf.gz" ;;
    all) INDEL_VCF="${INDEL_PREFIX}.all.vcf.gz" ;;
    *)
        echo "ERROR: IGV_INDEL_TIER must be one_read, two_read, three_read_q30, high_confidence_10x, or all." >&2
        exit 1
        ;;
esac

require_file "${COHORT_BAM}"
require_file "${COHORT_BAM}.bai"
require_file "${BAM_LIST}"

args=(
    --reference "${REF}"
    --bam "${COHORT_BAM}"
    --bam-list "${BAM_LIST}"
    --output-dir "${IGV_DIR}"
    --max-sv-loci "${IGV_MAX_SV_LOCI}"
    --max-indel-loci "${IGV_MAX_INDEL_LOCI}"
    --sv-flank "${IGV_SV_FLANK}"
    --indel-flank "${IGV_INDEL_FLANK}"
    --max-span-view "${IGV_MAX_SPAN_VIEW}"
    --color-by "${IGV_COLOR_BY}"
)

if [[ "${RUN_DELLY}" == "1" ]]; then
    require_file "${SV_VCF}"
    require_file "${SV_VCF}.tbi"
    args+=(--sv-vcf "${SV_VCF}")
fi

if [[ "${RUN_SHORT_INDELS}" == "1" ]]; then
    require_file "${INDEL_VCF}"
    require_file "${INDEL_VCF}.tbi"
    args+=(--indel-vcf "${INDEL_VCF}")
fi

if [[ "${RUN_DELLY}" != "1" && "${RUN_SHORT_INDELS}" != "1" ]]; then
    echo "ERROR: Both RUN_DELLY and RUN_SHORT_INDELS are disabled." >&2
    exit 1
fi

log "Generating IGV assets from BWA-MEM2 BAMs and ${IGV_INDEL_TIER} indel calls"
python3 "${SCRIPT_DIR}/06_make_igv_assets.py" "${args[@]}"
