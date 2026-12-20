#!/usr/bin/env bash

set -Eeuo pipefail
trap 'echo "ERROR: BWA-MEM2 preflight failed at line ${LINENO}" >&2' ERR

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=lib/common.sh
source "${SCRIPT_DIR}/lib/common.sh"
load_config "${1:-${SCRIPT_DIR}/config_100cell_synthetic_bwamem2.sh}"

for program in bwa-mem2 samtools bcftools python3; do
    require_program "${program}"
done
require_file "${REF}"

printf '\n=== BWA-MEM2 ===\n'
(bwa-mem2 version 2>/dev/null || bwa-mem2 2>&1 | head -n 8) || true

printf '\n=== CPU ===\n'
if command -v lscpu >/dev/null 2>&1; then
    lscpu | awk -F: '/Model name/ || /^CPU\(s\)/ || /Thread\(s\) per core/ || /Core\(s\) per socket/ {gsub(/^[ \t]+/,"",$2); print $1 ": " $2}'
fi
printf 'nproc: %s\n' "$(nproc)"
if grep -qw avx512bw /proc/cpuinfo; then
    echo 'SIMD available: AVX-512BW (BWA-MEM2 can auto-dispatch to AVX-512)'
elif grep -qw avx2 /proc/cpuinfo; then
    echo 'SIMD available: AVX2 (BWA-MEM2 can auto-dispatch to AVX2)'
elif grep -qw sse4_1 /proc/cpuinfo; then
    echo 'SIMD available: SSE4.1'
else
    echo 'WARNING: AVX2/AVX-512 not detected; BWA-MEM2 speedup may be smaller.' >&2
fi

printf '\n=== Host memory ===\n'
awk '/MemTotal/ {printf "Total RAM: %.1f GiB\n", $2/1024/1024}' /proc/meminfo
printf 'Configured: PARALLEL_CELLS=%s, THREADS_PER_CELL=%s, SORT_THREADS=%s, SORT_MEM=%s\n' \
    "${PARALLEL_CELLS}" "${THREADS_PER_CELL}" "${SORT_THREADS}" "${SORT_MEM}"

if (( PARALLEL_CELLS < 1 || THREADS_PER_CELL < 1 || SORT_THREADS < 1 )); then
    echo 'ERROR: PARALLEL_CELLS, THREADS_PER_CELL, and SORT_THREADS must all be >=1.' >&2
    exit 1
fi

requested_threads=$(( PARALLEL_CELLS * (THREADS_PER_CELL + SORT_THREADS) ))
available_threads="$(nproc)"
if (( requested_threads > available_threads )); then
    echo "WARNING: alignment configuration can request roughly ${requested_threads} worker threads on a ${available_threads}-thread machine." >&2
    echo '         Reduce PARALLEL_CELLS or THREADS_PER_CELL if the system becomes oversubscribed.' >&2
fi

printf '\n=== Reference indices ===\n'
if [[ ! -s "${REF}.fai" ]]; then
    echo "Missing samtools FASTA index: ${REF}.fai"
    echo "The alignment script will create it automatically."
else
    echo 'samtools FASTA index: present'
fi

# Modern BWA-MEM2 human indexes contain these files.  They are NOT compatible
# with the older BWA-MEM .bwt/.sa index and must be built separately.
missing=0
for suffix in .0123 .amb .ann .bwt.2bit.64 .pac; do
    if [[ ! -s "${REF}${suffix}" ]]; then
        echo "Missing BWA-MEM2 index: ${REF}${suffix}"
        missing=1
    fi
done
if (( missing )); then
    echo
    ref_bytes="$(stat -c %s "${REF}")"
    ref_gb="$(awk -v b="${ref_bytes}" 'BEGIN {printf "%.2f", b/1000000000}')"
    est_index_ram_gb="$(awk -v b="${ref_bytes}" 'BEGIN {printf "%.0f", 28*b/1000000000}')"
    echo "BWA-MEM2 indexing is required once before alignment."
    echo "Reference FASTA size: ~${ref_gb} GB"
    echo "Project documentation estimates index construction at roughly 28N GB RAM"
    echo "for an N-GB reference (~${est_index_ram_gb} GB by this rough estimate)."
    echo
    echo "Automatic index construction is disabled by default to avoid an OOM crash."
    echo "Build it intentionally with:"
    echo "  BUILD_BWAMEM2_INDEX=1 ./02_align_cells.sh <config>"
    echo "or directly:"
    printf '  bwa-mem2 index %q\n' "${REF}"

    if [[ "${BUILD_BWAMEM2_INDEX}" != "1" ]]; then
        echo >&2
        echo "PRECHECK STOP: BWA-MEM2 index is missing and BUILD_BWAMEM2_INDEX=1 was not supplied." >&2
        echo "This stop is intentional so the workflow cannot accidentally OOM during human-genome indexing." >&2
        exit 2
    fi
else
    echo 'BWA-MEM2 reference index: present'
fi

printf '\n=== Disk ===\n'
df -h "$(dirname -- "${REF}")" | tail -n 1 || true

echo
echo 'BWA-MEM2 preflight complete.'
