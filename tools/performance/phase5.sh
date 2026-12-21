#!/usr/bin/env bash
# Pin the previous engine. Hold the two previously optimized paths fixed.
set -euo pipefail
cd "$(dirname "$0")/../.."
suite=${SUITE:-$HOME/Downloads/RadiSeq-Bench}
out=${1:-integration-results/base-call-$(date +%Y%m%d-%H%M%S)}
jobs=${JOBS:-6}
ref=26eae2938217da80de65be91fc1f472fffd5c6d3
[[ ! -e "$out" ]] || { echo "Choose a fresh output directory" >&2; exit 1; }
[[ -r "$suite/bench.py" && -r "$suite/adapters.py" ]] || {
    echo "Set SUITE to the RadiSeq-Bench v1.1 directory" >&2; exit 1;
}
for feature in avx2 avx512f avx512bw popcnt; do
    grep -qw "$feature" /proc/cpuinfo || { echo "Four-way comparison requires $feature" >&2; exit 1; }
done
mkdir -p objects-native/phase4
tmp=$(mktemp -d "$PWD/objects-native/phase4.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
git archive "$ref" source include Makefile.native | tar -x -C "$tmp"
make -C "$tmp" -f Makefile.native -j"$jobs" CXX=g++ PERF=lto all
baseline="$PWD/objects-native/phase4/RadiSeq"
mv "$tmp/objects-native/lto/RadiSeq" "$baseline"
make -B -j"$jobs" CXX=g++ PERF=lto objects-native/lto/RadiSeq test-base-call objects-native/lto/base_call_benchmark
python3 tools/performance/replay.py --errors "$baseline"
python3 tools/performance/stages.py --suite "$suite" --errors "$baseline" \
    --profile "${PROFILE:-standard}" --cpus "${CPUS:-16}" --memory "${MEMORY:-96}" \
    --repeats "${REPEATS:-5}" --out "$out"
python3 tools/performance/error_micro.py "$out/micro.csv" --repeats "${REPEATS:-5}"
printf 'Results in %s\n' "$out"
