#!/usr/bin/env bash

set -Eeuo pipefail
trap 'echo "ERROR: BWA-MEM2 short-indel calling failed at line ${LINENO}" >&2' ERR

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=lib/common.sh
source "${SCRIPT_DIR}/lib/common.sh"
load_config "${1:-${SCRIPT_DIR}/config_100cell_synthetic_bwamem2.sh}"

if [[ "${RUN_SHORT_INDELS}" != "1" ]]; then
    log "RUN_SHORT_INDELS is disabled; no short indels will be called"
    exit 0
fi

for program in bcftools samtools; do
    require_program "${program}"
done
require_file "${REF}"

INDEL_DIR="${RESULTS_DIR}/indels"
COHORT_BAM="${RESULTS_DIR}/cohort/cohort.bwamem2.merged.bam"
safe_mkdir "${INDEL_DIR}"
require_file "${COHORT_BAM}"
if [[ ! -s "${COHORT_BAM}.bai" && ! -s "${COHORT_BAM%.bam}.bai" ]]; then
    echo "ERROR: BAM index is missing for ${COHORT_BAM}" >&2
    exit 1
fi

RAW_BCF="${INDEL_DIR}/cohort.bwamem2.raw.bcf"
NORM_BCF="${INDEL_DIR}/cohort.bwamem2.normalized.bcf"
ALL_INDELS="${INDEL_DIR}/cohort.bwamem2.short_indels.all.vcf.gz"
ONE_READ_VCF="${INDEL_DIR}/cohort.bwamem2.short_indels.one_read.vcf.gz"
TWO_READ_VCF="${INDEL_DIR}/cohort.bwamem2.short_indels.two_read.vcf.gz"
THREE_READ_Q30_VCF="${INDEL_DIR}/cohort.bwamem2.short_indels.three_read_q30.vcf.gz"
HIGH_CONF_VCF="${INDEL_DIR}/cohort.bwamem2.short_indels.high_confidence_10x.vcf.gz"

# Backwards-compatible defaults in case an older config file is supplied.
HIGH_CONF_MIN_ALT_READS="${HIGH_CONF_MIN_ALT_READS:-3}"
HIGH_CONF_MIN_QUAL="${HIGH_CONF_MIN_QUAL:-30}"
HIGH_CONF_STRICT_MAX_SIZE="${HIGH_CONF_STRICT_MAX_SIZE:-10}"
HIGH_CONF_LARGE_MIN_ALT_READS="${HIGH_CONF_LARGE_MIN_ALT_READS:-2}"

if [[ "${FORCE}" != "1" \
    && -s "${ONE_READ_VCF}" && -s "${ONE_READ_VCF}.tbi" \
    && -s "${TWO_READ_VCF}" && -s "${TWO_READ_VCF}.tbi" \
    && -s "${THREE_READ_Q30_VCF}" && -s "${THREE_READ_Q30_VCF}.tbi" \
    && -s "${HIGH_CONF_VCF}" && -s "${HIGH_CONF_VCF}.tbi" ]]; then
    log "Skipping existing indexed BWA-MEM2 short-indel VCFs"
    exit 0
fi

log "Calling short variants from the BWA-MEM2-aligned merged BAM"
bcftools mpileup \
    -Ou \
    -f "${REF}" \
    -q "${INDEL_MIN_MQ}" \
    -Q "${INDEL_MIN_BQ}" \
    -d "${MAX_PILEUP_DEPTH}" \
    -m 1 \
    -F 0 \
    -p \
    --indel-size "${MPILEUP_INDEL_SIZE}" \
    -a FORMAT/AD,FORMAT/DP \
    "${COHORT_BAM}" \
| bcftools call \
    -m \
    -v \
    --ploidy 2 \
    -Ob \
    -o "${RAW_BCF}"

bcftools index -f "${RAW_BCF}"

bcftools norm \
    -f "${REF}" \
    -m -any \
    -Ob \
    -o "${NORM_BCF}" \
    "${RAW_BCF}"
bcftools index -f "${NORM_BCF}"

# Preserve the current RadiSeq truth-classification range, default 1-100 bp.
bcftools view \
    -v indels \
    -i "ABS(ILEN)>=${MIN_SHORT_INDEL_SIZE} && ABS(ILEN)<=${MAX_SHORT_INDEL_SIZE}" \
    -Oz \
    --threads "${THREADS_TOTAL}" \
    -o "${ALL_INDELS}" \
    "${NORM_BCF}"
bcftools index -f -t "${ALL_INDELS}"

# At least one ALT-supporting read in any individual cell.
bcftools view \
    -i 'MAX(FMT/AD[:1])>=1' \
    -Oz \
    --threads "${THREADS_TOTAL}" \
    -o "${ONE_READ_VCF}" \
    "${ALL_INDELS}"
bcftools index -f -t "${ONE_READ_VCF}"

# At least two ALT-supporting reads in any individual cell.
bcftools view \
    -i 'MAX(FMT/AD[:1])>=2' \
    -Oz \
    --threads "${THREADS_TOTAL}" \
    -o "${TWO_READ_VCF}" \
    "${ALL_INDELS}"
bcftools index -f -t "${TWO_READ_VCF}"

# Fully stringent tier across the complete 1-100 bp short-indel range.
# Default: >=3 ALT-supporting reads in one cell AND site QUAL >=30.
bcftools view \
    -i "MAX(FMT/AD[:1])>=${HIGH_CONF_MIN_ALT_READS} && QUAL>=${HIGH_CONF_MIN_QUAL}" \
    -Oz \
    --threads "${THREADS_TOTAL}" \
    -o "${THREE_READ_Q30_VCF}" \
    "${ALL_INDELS}"
bcftools index -f -t "${THREE_READ_Q30_VCF}"

# Recommended 10x high-confidence tier.
# Small indels (default 1-10 bp), where false positives are the main concern,
# must satisfy the strict >=3 ALT-read + QUAL>=30 rule. Larger short indels
# retain the validated >=2 ALT-read criterion to avoid unnecessarily reducing
# sensitivity where calling is already more difficult.
bcftools view \
    -i "((ABS(ILEN)<=${HIGH_CONF_STRICT_MAX_SIZE} && MAX(FMT/AD[:1])>=${HIGH_CONF_MIN_ALT_READS} && QUAL>=${HIGH_CONF_MIN_QUAL}) || (ABS(ILEN)>${HIGH_CONF_STRICT_MAX_SIZE} && MAX(FMT/AD[:1])>=${HIGH_CONF_LARGE_MIN_ALT_READS}))" \
    -Oz \
    --threads "${THREADS_TOTAL}" \
    -o "${HIGH_CONF_VCF}" \
    "${ALL_INDELS}"
bcftools index -f -t "${HIGH_CONF_VCF}"

for tier in all one_read two_read three_read_q30 high_confidence_10x; do
    case "${tier}" in
        all) vcf="${ALL_INDELS}" ;;
        one_read) vcf="${ONE_READ_VCF}" ;;
        two_read) vcf="${TWO_READ_VCF}" ;;
        three_read_q30) vcf="${THREE_READ_Q30_VCF}" ;;
        high_confidence_10x) vcf="${HIGH_CONF_VCF}" ;;
    esac
    bcftools stats "${vcf}" > "${INDEL_DIR}/cohort.bwamem2.short_indels.${tier}.stats.txt"
done

{
    printf 'chrom\tpos\tid\tref\talt\tindel_type\tindel_size\tqual\tfilter\n'
    bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER\n' "${ONE_READ_VCF}" \
    | awk -F '\t' 'BEGIN {OFS="\t"} {
        size=length($5)-length($4);
        type=(size>0 ? "INS" : "DEL");
        if (size<0) size=-size;
        print $1,$2,$3,$4,$5,type,size,$6,$7;
    }'
} > "${INDEL_DIR}/cohort.bwamem2.short_indels.sites.tsv"

{
    printf 'chrom\tpos\tid\tref\talt\tsample\tgt\tdp\tad\n'
    bcftools query \
        -i 'FMT/AD[:1]>=1' \
        -f '[%CHROM\t%POS\t%ID\t%REF\t%ALT\t%SAMPLE\t%GT\t%DP\t%AD\n]' \
        "${ONE_READ_VCF}" || true
} > "${INDEL_DIR}/cohort.bwamem2.short_indels.carriers.tsv"

{
    printf 'indel_type\tcount\n'
    awk -F '\t' 'NR>1 {count[$6]++} END {for (type in count) print type "\t" count[type]}' \
        "${INDEL_DIR}/cohort.bwamem2.short_indels.sites.tsv" \
    | sort -k2,2nr -k1,1
} > "${INDEL_DIR}/cohort.bwamem2.short_indels.type_counts.tsv"

ALL_COUNT="$(bcftools view -H "${ALL_INDELS}" | wc -l)"
ONE_COUNT="$(bcftools view -H "${ONE_READ_VCF}" | wc -l)"
TWO_COUNT="$(bcftools view -H "${TWO_READ_VCF}" | wc -l)"
THREE_Q30_COUNT="$(bcftools view -H "${THREE_READ_Q30_VCF}" | wc -l)"
HIGH_CONF_COUNT="$(bcftools view -H "${HIGH_CONF_VCF}" | wc -l)"

{
    printf 'aligner\tall_indels\tone_read_indels\ttwo_read_indels\tthree_read_q30_indels\thigh_confidence_10x_indels\n'
    printf 'bwamem2\t%s\t%s\t%s\t%s\t%s\n' \
        "${ALL_COUNT}" "${ONE_COUNT}" "${TWO_COUNT}" "${THREE_Q30_COUNT}" "${HIGH_CONF_COUNT}"
} > "${INDEL_DIR}/cohort.bwamem2_indel_counts.tsv"

log "BWA-MEM2 short-indel outputs ready"
log "Retained records: all=${ALL_COUNT}, one-read=${ONE_COUNT}, two-read=${TWO_COUNT}, three-read-Q30=${THREE_Q30_COUNT}, high-confidence-10x=${HIGH_CONF_COUNT}"
