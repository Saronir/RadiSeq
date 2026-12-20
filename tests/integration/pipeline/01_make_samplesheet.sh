#!/usr/bin/env bash

set -Eeuo pipefail
trap 'echo "ERROR: Sample-sheet generation failed at line ${LINENO}" >&2' ERR

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=lib/common.sh
source "${SCRIPT_DIR}/lib/common.sh"
load_config "${1:-${SCRIPT_DIR}/config_100cell_synthetic_bwamem2.sh}"

safe_mkdir "$(dirname -- "${SAMPLE_SHEET}")"
FASTQ_DIR_ABS="$(absolute_path "${FASTQ_DIR}")"
TMP="${SAMPLE_SHEET}.tmp.$$"

find_fastq() {
    local sample="$1"
    local mate="$2"
    local suffix
    for suffix in \
        "_${mate}.fastq.gz" \
        "_${mate}.fq.gz" \
        "_${mate}.fastq" \
        "_${mate}.fq"; do
        if [[ -s "${FASTQ_DIR_ABS}/${sample}${suffix}" ]]; then
            printf '%s\n' "${FASTQ_DIR_ABS}/${sample}${suffix}"
            return 0
        fi
    done
    return 1
}

printf 'sample\tr1\tr2\n' > "${TMP}"

for cell_number in $(seq "${CELL_START}" "${CELL_END}"); do
    sample="${SAMPLE_PREFIX}${cell_number}"

    if ! r1="$(find_fastq "${sample}" R1)"; then
        echo "ERROR: Could not find R1 FASTQ for ${sample} in ${FASTQ_DIR_ABS}" >&2
        rm -f "${TMP}"
        exit 1
    fi

    if ! r2="$(find_fastq "${sample}" R2)"; then
        echo "ERROR: Could not find R2 FASTQ for ${sample} in ${FASTQ_DIR_ABS}" >&2
        rm -f "${TMP}"
        exit 1
    fi

    printf '%s\t%s\t%s\n' "${sample}" "${r1}" "${r2}" >> "${TMP}"
done

mv -f -- "${TMP}" "${SAMPLE_SHEET}"
log "Wrote $(($(wc -l < "${SAMPLE_SHEET}") - 1)) samples to ${SAMPLE_SHEET}"
