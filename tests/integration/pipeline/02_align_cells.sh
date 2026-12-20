#!/usr/bin/env bash

set -Eeuo pipefail
trap 'echo "ERROR: BWA-MEM2 cell alignment failed at line ${LINENO}" >&2' ERR

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=lib/common.sh
source "${SCRIPT_DIR}/lib/common.sh"
load_config "${1:-${SCRIPT_DIR}/config_100cell_synthetic_bwamem2.sh}"

for program in bwa-mem2 samtools; do
    require_program "${program}"
done
require_file "${REF}"
require_file "${SAMPLE_SHEET}"

BAM_ROOT="${RESULTS_DIR}/bams"
BAM_DIR="${BAM_ROOT}/bwamem2"
QC_DIR="${RESULTS_DIR}/qc"
LOG_DIR="${RESULTS_DIR}/logs"
TMP_ROOT="${ALIGN_TMP_ROOT}"
TIMING_DIR="${RESULTS_DIR}/timing"
safe_mkdir "${BAM_ROOT}"
safe_mkdir "${BAM_DIR}"
safe_mkdir "${QC_DIR}"
safe_mkdir "${LOG_DIR}"
safe_mkdir "${TMP_ROOT}"
safe_mkdir "${TIMING_DIR}"

if [[ ! -s "${REF}.fai" ]]; then
    log "Building samtools FASTA index"
    samtools faidx "${REF}"
fi

need_index=0
for suffix in .0123 .amb .ann .bwt.2bit.64 .pac; do
    if [[ ! -s "${REF}${suffix}" ]]; then
        need_index=1
        break
    fi
done
if (( need_index )); then
    if [[ "${BUILD_BWAMEM2_INDEX}" != "1" ]]; then
        echo "ERROR: BWA-MEM2 index files are missing for ${REF}." >&2
        echo "       Original BWA index files cannot be reused by BWA-MEM2." >&2
        echo "       Automatic BWA-MEM2 indexing is disabled because human-genome" >&2
        echo "       index construction can require substantially more than 64 GiB RAM." >&2
        echo "       Run 00_check_bwamem2.sh for the estimated requirement." >&2
        echo "       If you intentionally want to build it here, rerun with:" >&2
        echo "         BUILD_BWAMEM2_INDEX=1 ./02_align_cells.sh <config>" >&2
        exit 1
    fi
    log "Building BWA-MEM2 index (one-time setup)"
    bwa-mem2 index "${REF}"
fi

# Convert the optional string to an argv array intentionally.  This permits
# simple flags such as '-M' while keeping the default empty and reproducible.
BWAMEM2_EXTRA=()
if [[ -n "${BWAMEM2_EXTRA_ARGS}" ]]; then
    # shellcheck disable=SC2206
    BWAMEM2_EXTRA=( ${BWAMEM2_EXTRA_ARGS} )
fi

align_one() {
    local sample="$1"
    local r1="$2"
    local r2="$3"

    require_file "${r1}"
    require_file "${r2}"

    local bam="${BAM_DIR}/${sample}.bwamem2.sorted.bam"
    local log_file="${LOG_DIR}/${sample}.bwamem2.log"
    local sort_tmp="${TMP_ROOT}/${sample}"
    local timing_file="${TIMING_DIR}/${sample}.bwamem2.tsv"
    local rg
    printf -v rg '@RG\tID:%s\tSM:%s\tLB:RadiSeq-lowdepth\tPL:ILLUMINA\tPU:%s' \
        "${sample}" "${sample}" "${sample}"

    if [[ "${FORCE}" != "1" && -s "${bam}" && ( -s "${bam}.bai" || -s "${bam%.bam}.bai" ) ]]; then
        if samtools quickcheck -q "${bam}"; then
            log "Skipping existing valid BWA-MEM2 BAM for ${sample}"
            return 0
        fi
    fi

    rm -rf -- "${sort_tmp}"
    safe_mkdir "${sort_tmp}"
    rm -f -- "${bam}" "${bam}.bai" "${bam%.bam}.bai"

    local start_epoch end_epoch elapsed
    start_epoch="$(date +%s)"
    log "Aligning ${sample} with BWA-MEM2 (${THREADS_PER_CELL} alignment threads + ${SORT_THREADS} sort threads)"

    # The fixed -K value makes batching independent of thread count and makes
    # BWA-MEM/BWA-MEM2 cross-validation easier to reproduce.
    if [[ -x /usr/bin/time ]]; then
        /usr/bin/time -v \
            bwa-mem2 mem \
                -t "${THREADS_PER_CELL}" \
                -K "${BWAMEM2_CHUNK_BASES}" \
                -R "${rg}" \
                "${BWAMEM2_EXTRA[@]}" \
                "${REF}" "${r1}" "${r2}" \
                2> "${log_file}" \
        | samtools sort \
            -@ "${SORT_THREADS}" \
            -m "${SORT_MEM}" \
            -T "${sort_tmp}/sort" \
            -o "${bam}" \
            -
    else
        bwa-mem2 mem \
            -t "${THREADS_PER_CELL}" \
            -K "${BWAMEM2_CHUNK_BASES}" \
            -R "${rg}" \
            "${BWAMEM2_EXTRA[@]}" \
            "${REF}" "${r1}" "${r2}" \
            2> "${log_file}" \
        | samtools sort \
            -@ "${SORT_THREADS}" \
            -m "${SORT_MEM}" \
            -T "${sort_tmp}/sort" \
            -o "${bam}" \
            -
    fi

    samtools quickcheck -v "${bam}"
    samtools index -@ "${SORT_THREADS}" "${bam}"

    samtools flagstat -@ "${SORT_THREADS}" "${bam}" \
        > "${QC_DIR}/${sample}.bwamem2.flagstat.txt"
    samtools coverage "${bam}" \
        > "${QC_DIR}/${sample}.bwamem2.coverage.tsv"
    samtools idxstats "${bam}" \
        > "${QC_DIR}/${sample}.bwamem2.idxstats.tsv"

    end_epoch="$(date +%s)"
    elapsed=$(( end_epoch - start_epoch ))
    local max_rss_kb=""
    if [[ -s "${log_file}" ]]; then
        max_rss_kb="$(awk -F: '/Maximum resident set size/ {gsub(/[[:space:]]/, "", $2); value=$2} END {print value}' "${log_file}")"
    fi
    {
        printf 'sample\telapsed_seconds\tbwamem2_max_rss_kb\tbam_bytes\n'
        printf '%s\t%s\t%s\t%s\n' "${sample}" "${elapsed}" "${max_rss_kb}" "$(stat -c %s "${bam}")"
    } > "${timing_file}"

    rm -rf -- "${sort_tmp}"
    log "Finished BWA-MEM2 alignment for ${sample} in ${elapsed}s"
}

# Bounded worker pool.  Validation defaults to one cell at a time; after peak
# RSS is measured, PARALLEL_CELLS can be increased for larger runs.  Each
# BWA-MEM2 process loads its own human index, so concurrency is intentionally
# configurable rather than automatically increased.
failed=0
while IFS=$'\t' read -r sample r1 r2; do
    [[ "${sample}" == "sample" ]] && continue

    while (( $(jobs -rp | wc -l) >= PARALLEL_CELLS )); do
        if ! wait -n; then
            failed=1
            break
        fi
    done
    (( failed )) && break

    align_one "${sample}" "${r1}" "${r2}" &
done < "${SAMPLE_SHEET}"

while (( $(jobs -rp | wc -l) > 0 )); do
    if ! wait -n; then
        failed=1
    fi
done

if (( failed )); then
    echo "ERROR: At least one BWA-MEM2 alignment job failed." >&2
    exit 1
fi

BAM_LIST="${RESULTS_DIR}/bwamem2_bams.list"
tmp_list="${BAM_LIST}.tmp.$$"
: > "${tmp_list}"
while IFS=$'\t' read -r sample r1 r2; do
    [[ "${sample}" == "sample" ]] && continue
    bam="$(absolute_path "${BAM_DIR}/${sample}.bwamem2.sorted.bam")"
    require_file "${bam}"
    printf '%s\n' "${bam}" >> "${tmp_list}"
done < "${SAMPLE_SHEET}"
mv -f -- "${tmp_list}" "${BAM_LIST}"

# Aggregate per-cell timing into one simple table.
TIMING_SUMMARY="${TIMING_DIR}/bwamem2_alignment_timing.tsv"
{
    printf 'sample\telapsed_seconds\tbwamem2_max_rss_kb\tbam_bytes\n'
    while IFS=$'\t' read -r sample r1 r2; do
        [[ "${sample}" == "sample" ]] && continue
        tf="${TIMING_DIR}/${sample}.bwamem2.tsv"
        if [[ -s "${tf}" ]]; then
            tail -n +2 "${tf}"
        fi
    done < "${SAMPLE_SHEET}"
} > "${TIMING_SUMMARY}"

log "BWA-MEM2 BAM list: ${BAM_LIST}"
log "Alignment timing summary: ${TIMING_SUMMARY}"
log "All BWA-MEM2 cell alignments completed"
