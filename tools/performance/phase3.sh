#!/usr/bin/env bash
# Hold flags and workload constant. Use the phase 2 commit for binary search.
set -euo pipefail
cd "$(dirname "$0")/../.."
suite=${SUITE:-$HOME/Downloads/RadiSeq-Bench}
out=${1:-integration-results/quality-$(date +%Y%m%d-%H%M%S)}
jobs=${JOBS:-6}
ref=fd67f5efd49ddc85afa56732ae2629833a50a694
[[ ! -e "$out" ]] || { echo "Choose a fresh output directory" >&2; exit 1; }
[[ -r "$suite/bench.py" && -r "$suite/adapters.py" ]] || {
    echo "Set SUITE to the RadiSeq-Bench v1.1 directory" >&2; exit 1;
}
grep -qw avx2 /proc/cpuinfo || { echo "The three-way comparison needs AVX2" >&2; exit 1; }
mkdir -p objects-native
tmp=$(mktemp -d "$PWD/objects-native/phase2.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
git archive "$ref" source include Makefile.native | tar -x -C "$tmp"
make -C "$tmp" -f Makefile.native -j"$jobs" CXX=g++ PERF=lto all
baseline="$PWD/objects-native/phase2/RadiSeq"
mkdir -p "$(dirname "$baseline")"
mv "$tmp/objects-native/lto/RadiSeq" "$baseline"
make -B -j"$jobs" CXX=g++ PERF=lto objects-native/lto/RadiSeq test-quality-sampler quality-benchmark
python3 tools/performance/replay.py --samplers "$baseline"
python3 tools/performance/stages.py --suite "$suite" --samplers "$baseline" \
    --profile "${PROFILE:-standard}" --cpus "${CPUS:-16}" --memory "${MEMORY:-96}" \
    --repeats "${REPEATS:-5}" --out "$out"
python3 tools/performance/quality_micro.py "$out/micro.csv" --repeats "${REPEATS:-5}"
printf 'Results in %s\n' "$out"
