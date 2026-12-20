#!/usr/bin/env bash

set -Eeuo pipefail
trap 'echo "ERROR: BWA-MEM2 cohort BAM construction failed at line ${LINENO}" >&2' ERR

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=lib/common.sh
source "${SCRIPT_DIR}/lib/common.sh"
load_config "${1:-${SCRIPT_DIR}/config_100cell_synthetic_bwamem2.sh}"

require_program samtools
require_file "${SAMPLE_SHEET}"
require_file "${RESULTS_DIR}/bwamem2_bams.list"

COHORT_DIR="${RESULTS_DIR}/cohort"
safe_mkdir "${COHORT_DIR}"

BAM_LIST="${RESULTS_DIR}/bwamem2_bams.list"
MERGED_BAM="${COHORT_DIR}/cohort.bwamem2.merged.bam"
QC_PREFIX="cohort.bwamem2"

expected_samples="$(awk 'NR>1 {count++} END {print count+0}' "${SAMPLE_SHEET}")"
bam_count="$(awk 'NF {count++} END {print count+0}' "${BAM_LIST}")"

if (( bam_count == 0 )); then
    echo "ERROR: No BAMs were listed in ${BAM_LIST}" >&2
    exit 1
fi
if [[ "${bam_count}" != "${expected_samples}" ]]; then
    echo "ERROR: BWA-MEM2 BAM list has ${bam_count} files but sample sheet has ${expected_samples} cells." >&2
    exit 1
fi

if [[ "${FORCE}" != "1" && -s "${MERGED_BAM}" && -s "${MERGED_BAM}.bai" ]]; then
    if samtools quickcheck -q "${MERGED_BAM}"; then
        log "Skipping existing valid BWA-MEM2 merged BAM: ${MERGED_BAM}"
        exit 0
    fi
fi

temp_bam="${MERGED_BAM}.tmp.$$"
log "Merging ${bam_count} BWA-MEM2 cell BAMs"
samtools merge \
    -@ "${THREADS_TOTAL}" \
    -1 \
    -f \
    -b "${BAM_LIST}" \
    -o "${temp_bam}"

samtools quickcheck -v "${temp_bam}"
mv -f -- "${temp_bam}" "${MERGED_BAM}"
samtools index -@ "${THREADS_TOTAL}" "${MERGED_BAM}"

samtools flagstat -@ "${THREADS_TOTAL}" "${MERGED_BAM}" \
    > "${COHORT_DIR}/${QC_PREFIX}.flagstat.txt"
samtools coverage "${MERGED_BAM}" \
    > "${COHORT_DIR}/${QC_PREFIX}.coverage.tsv"
samtools idxstats "${MERGED_BAM}" \
    > "${COHORT_DIR}/${QC_PREFIX}.idxstats.tsv"

READ_GROUPS="${COHORT_DIR}/${QC_PREFIX}.read_groups.tsv"
{
    printf 'read_group\tsample\tlibrary\tplatform\n'
    samtools view -H "${MERGED_BAM}" \
    | awk -F '\t' '
        $1=="@RG" {
            id="."; sm="."; lb="."; pl=".";
            for (i=2; i<=NF; i++) {
                if ($i ~ /^ID:/) id=substr($i,4);
                else if ($i ~ /^SM:/) sm=substr($i,4);
                else if ($i ~ /^LB:/) lb=substr($i,4);
                else if ($i ~ /^PL:/) pl=substr($i,4);
            }
            print id "\t" sm "\t" lb "\t" pl;
        }'
} > "${READ_GROUPS}"

observed_samples="$(awk 'NR>1 {count[$2]=1} END {for (sample in count) n++; print n+0}' "${READ_GROUPS}")"
if [[ "${observed_samples}" != "${expected_samples}" ]]; then
    echo "ERROR: expected ${expected_samples} cells but found ${observed_samples} unique SM tags in the BWA-MEM2 cohort BAM." >&2
    exit 1
fi

log "BWA-MEM2 merged BAM ready: ${MERGED_BAM}"
log "Verified ${observed_samples} cell identities"
