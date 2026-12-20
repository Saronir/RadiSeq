#!/usr/bin/env bash
# RadiSeq 100-cell synthetic-genome BWA-MEM2 structural-variant + short-indel configuration.
#
# Defaults expect CELL_0 ... CELL_99 FASTQs generated from RadiSeq's compact
# synthetic diploid reference. Override REF/FASTQ_DIR/RESULTS_DIR on the command
# line when testing different synthetic references or coverage levels.

REF="${REF:-../../radiseq_humanlike_reference.fa}"
FASTQ_DIR="${FASTQ_DIR:-../../output_100cell_synthetic}"
RESULTS_DIR="${RESULTS_DIR:-synthetic_results_100cell_bwamem2}"

SAMPLE_PREFIX="${SAMPLE_PREFIX:-CELL_}"
CELL_START="${CELL_START:-0}"
CELL_END="${CELL_END:-99}"
SAMPLE_SHEET="${SAMPLE_SHEET:-${RESULTS_DIR}/samples.tsv}"

# -------------------------------------------------------------------------
# CPU / BWA-MEM2 alignment resources
# -------------------------------------------------------------------------
# The synthetic reference is much smaller than GRCh38, so several cells can
# be aligned concurrently without loading multiple multi-gigabyte human indexes.
# These defaults use 4 concurrent cells x (4 BWA + 2 sort threads) = 24 threads.
# Reduce PARALLEL_CELLS if your synthetic genome or FASTQs are unusually large.
THREADS_TOTAL="${THREADS_TOTAL:-24}"
PARALLEL_CELLS="${PARALLEL_CELLS:-4}"
THREADS_PER_CELL="${THREADS_PER_CELL:-4}"
SORT_THREADS="${SORT_THREADS:-2}"
SORT_MEM="${SORT_MEM:-512M}"

# BWA-MEM2 uses the same command-line interface as BWA-MEM.  Keep -K fixed so
# cross-validation is reproducible across machines/thread counts.
BWAMEM2_CHUNK_BASES="${BWAMEM2_CHUNK_BASES:-10000000}"

# Optional extra BWA-MEM2 arguments, supplied as one shell string.
# Example: BWAMEM2_EXTRA_ARGS='-M'
BWAMEM2_EXTRA_ARGS="${BWAMEM2_EXTRA_ARGS:-}"

# Temp files for samtools sort.
ALIGN_TMP_ROOT="${ALIGN_TMP_ROOT:-${RESULTS_DIR}/tmp/bwamem2}"

# The compact synthetic reference is safe to index automatically on the first
# run. Set BUILD_BWAMEM2_INDEX=0 if you want the preflight to stop instead.
BUILD_BWAMEM2_INDEX="${BUILD_BWAMEM2_INDEX:-1}"

# -------------------------------------------------------------------------
# Short-indel calling
# -------------------------------------------------------------------------
RUN_SHORT_INDELS="${RUN_SHORT_INDELS:-1}"
INDEL_MIN_MQ="${INDEL_MIN_MQ:-10}"
INDEL_MIN_BQ="${INDEL_MIN_BQ:-10}"
MAX_PILEUP_DEPTH="${MAX_PILEUP_DEPTH:-10000}"
MIN_SHORT_INDEL_SIZE="${MIN_SHORT_INDEL_SIZE:-1}"
MAX_SHORT_INDEL_SIZE="${MAX_SHORT_INDEL_SIZE:-100}"
MPILEUP_INDEL_SIZE="${MPILEUP_INDEL_SIZE:-110}"

# Additional high-confidence tier intended for the final 10x analysis.
# The fully stringent three_read_q30 file applies these criteria to all
# 1-100 bp indels.  The recommended high_confidence_10x file applies them
# only to 1-HIGH_CONF_STRICT_MAX_SIZE bp indels and retains >=2 reads above
# that size to preserve sensitivity.
HIGH_CONF_MIN_ALT_READS="${HIGH_CONF_MIN_ALT_READS:-3}"
HIGH_CONF_MIN_QUAL="${HIGH_CONF_MIN_QUAL:-30}"
HIGH_CONF_STRICT_MAX_SIZE="${HIGH_CONF_STRICT_MAX_SIZE:-10}"
HIGH_CONF_LARGE_MIN_ALT_READS="${HIGH_CONF_LARGE_MIN_ALT_READS:-2}"

# Which read-support tier IGV loads:
# one_read, two_read, three_read_q30, high_confidence_10x, or all.
IGV_INDEL_TIER="${IGV_INDEL_TIER:-one_read}"

# -------------------------------------------------------------------------
# Structural variants
# -------------------------------------------------------------------------
RUN_DELLY="${RUN_DELLY:-1}"
DELLY_MIN_MAPQ="${DELLY_MIN_MAPQ:-20}"
DELLY_MIN_CLIP="${DELLY_MIN_CLIP:-15}"
SV_ALLOWED_TYPES="${SV_ALLOWED_TYPES:-DEL,DUP,INV,INS,BND,TRA}"
MIN_SV_SIZE="${MIN_SV_SIZE:-101}"
SV_PASS_ONLY="${SV_PASS_ONLY:-0}"
SV_MIN_QUAL="${SV_MIN_QUAL:-0}"

# Optional Manta post-processing module. The main launcher does NOT run Manta.
# For 100 cells, joint Manta should be treated as an experimental extra; use
# run_manta_100cell_synthetic.sh only when you specifically want to test it.
MANTA_THREADS="${MANTA_THREADS:-${THREADS_TOTAL}}"
MANTA_HIGH_SENSITIVITY="${MANTA_HIGH_SENSITIVITY:-0}"
MANTA_MIN_EDGE_OBSERVATIONS="${MANTA_MIN_EDGE_OBSERVATIONS:-2}"
MANTA_MIN_CANDIDATE_SPANNING_COUNT="${MANTA_MIN_CANDIDATE_SPANNING_COUNT:-2}"
MANTA_POSTPROCESS="${MANTA_POSTPROCESS:-1}"

# IGV assets.
IGV_MAX_SV_LOCI="${IGV_MAX_SV_LOCI:-100}"
IGV_MAX_INDEL_LOCI="${IGV_MAX_INDEL_LOCI:-100}"
IGV_SV_FLANK="${IGV_SV_FLANK:-500}"
IGV_INDEL_FLANK="${IGV_INDEL_FLANK:-100}"
IGV_MAX_SPAN_VIEW="${IGV_MAX_SPAN_VIEW:-50000}"
IGV_COLOR_BY="${IGV_COLOR_BY:-PAIR_ORIENTATION}"

# Set FORCE=1 to rebuild existing BAM/VCF outputs.
FORCE="${FORCE:-0}"
