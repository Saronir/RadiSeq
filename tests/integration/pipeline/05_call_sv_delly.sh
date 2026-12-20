#!/usr/bin/env bash

set -Eeuo pipefail
trap 'echo "ERROR: SV Delly calling failed at line ${LINENO}" >&2' ERR

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=lib/common.sh
source "${SCRIPT_DIR}/lib/common.sh"
load_config "${1:-${SCRIPT_DIR}/config_100cell_synthetic_bwamem2.sh}"

if [[ "${RUN_DELLY}" != "1" ]]; then
    log "RUN_DELLY is disabled; no structural variants will be called"
    exit 0
fi

for program in delly bcftools python3; do
    require_program "${program}"
done
require_file "${REF}"
require_file "${RESULTS_DIR}/bwamem2_bams.list"
require_file "${SCRIPT_DIR}/filter_sv_vcf.py"

mapfile -t BAMS < <(awk 'NF {print}' "${RESULTS_DIR}/bwamem2_bams.list")
if (( ${#BAMS[@]} == 0 )); then
    echo "ERROR: No BWA-MEM2 BAM files were found in ${RESULTS_DIR}/bwamem2_bams.list" >&2
    exit 1
fi
for bam in "${BAMS[@]}"; do
    require_file "${bam}"
    if [[ ! -s "${bam}.bai" && ! -s "${bam%.bam}.bai" ]]; then
        echo "ERROR: BAM index is missing for ${bam}" >&2
        exit 1
    fi
done

SV_DIR="${RESULTS_DIR}/sv"
safe_mkdir "${SV_DIR}"
RAW_BCF="${SV_DIR}/cohort.delly.raw.bcf"
SV_VCF="${SV_DIR}/cohort.delly.sv_only.vcf.gz"
FILTER_LOG="${SV_DIR}/cohort.delly.sv_filter.log"

if [[ "${FORCE}" != "1" && -s "${SV_VCF}" && -s "${SV_VCF}.tbi" ]]; then
    log "Skipping existing indexed SV VCF: ${SV_VCF}"
    exit 0
fi

log "Running Delly discovery across ${#BAMS[@]} BWA-MEM2-aligned low-depth cells"
delly sr \
    -q "${DELLY_MIN_MAPQ}" \
    -s "${DELLY_MIN_CLIP}" \
    -g "${REF}" \
    -o "${RAW_BCF}" \
    "${BAMS[@]}"

bcftools index -f "${RAW_BCF}"

filter_args=(
    --min-size "${MIN_SV_SIZE}"
    --allowed-types "${SV_ALLOWED_TYPES}"
    --min-qual "${SV_MIN_QUAL}"
)
if [[ "${SV_PASS_ONLY}" == "1" ]]; then
    filter_args+=(--pass-only)
fi

log "Removing SNVs and indels shorter than ${MIN_SV_SIZE} bp"
bcftools view -Ov "${RAW_BCF}" \
| python3 "${SCRIPT_DIR}/filter_sv_vcf.py" "${filter_args[@]}" 2> "${FILTER_LOG}" \
| bcftools view \
    -Oz \
    --threads "${THREADS_TOTAL}" \
    -o "${SV_VCF}"

bcftools index -f -t "${SV_VCF}"

{
    printf 'chrom\tpos\tid\tref\talt\tqual\tfilter\tsvtype\tend\tsvlen\tchr2\tpos2\n'
    bcftools query \
        -u \
        -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/SVTYPE\t%INFO/END\t%INFO/SVLEN\t%INFO/CHR2\t%INFO/POS2\n' \
        "${SV_VCF}"
} > "${SV_DIR}/cohort.delly.sv_sites.tsv"

{
    printf 'chrom\tpos\tid\tsvtype\tsample\tgt\tdv\trv\tdr\trr\n'
    bcftools query \
        -u \
        -i 'GT="alt"' \
        -f '[%CHROM\t%POS\t%ID\t%INFO/SVTYPE\t%SAMPLE\t%GT\t%DV\t%RV\t%DR\t%RR\n]' \
        "${SV_VCF}" || true
} > "${SV_DIR}/cohort.delly.sv_carriers.tsv"

{
    printf 'svtype\tcount\n'
    bcftools query -u -f '%INFO/SVTYPE\n' "${SV_VCF}" \
    | awk 'NF {count[$1]++} END {for (type in count) print type "\t" count[type]}' \
    | sort -k2,2nr -k1,1
} > "${SV_DIR}/cohort.delly.svtype_counts.tsv"

bcftools stats "${SV_VCF}" > "${SV_DIR}/cohort.delly.sv_only.stats.txt"

variant_count="$(bcftools view -H "${SV_VCF}" | wc -l)"
log "SV VCF is ready: ${SV_VCF}"
log "Retained ${variant_count} structural-variant records"
log "Filter details: ${FILTER_LOG}"
