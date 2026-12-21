#!/usr/bin/env bash
# Compare with the actual phase 3 build and keep quality sampling identical.
set -euo pipefail
cd "$(dirname "$0")/../.."
suite=${SUITE:-$HOME/Downloads/RadiSeq-Bench}
out=${1:-integration-results/reverse-$(date +%Y%m%d-%H%M%S)}
jobs=${JOBS:-6}
ref=2b4e72c678d395d3f0c1210fca8af09e9a0ce6ea
[[ ! -e "$out" ]] || { echo "Choose a fresh output directory" >&2; exit 1; }
[[ -r "$suite/bench.py" && -r "$suite/adapters.py" ]] || {
    echo "Set SUITE to the RadiSeq-Bench v1.1 directory" >&2; exit 1;
}
for feature in avx2 avx512f avx512bw popcnt; do
    grep -qw "$feature" /proc/cpuinfo || { echo "Three-way run requires $feature" >&2; exit 1; }
done
mkdir -p objects-native/phase3
tmp=$(mktemp -d "$PWD/objects-native/phase3.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
git archive "$ref" source include Makefile.native | tar -x -C "$tmp"
driver="$PWD/tools/performance/reverse.mk"
make -C "$tmp" -f Makefile.native -f "$driver" -j"$jobs" CXX=g++ PERF=lto all reverse-micro
base="$PWD/objects-native/phase3"
mv "$tmp"/objects-native/lto/{RadiSeq,reverse_micro} "$base/"
make -B -j"$jobs" CXX=g++ PERF=lto objects-native/lto/RadiSeq test-reverse-complement
make -f Makefile.native -f "$driver" CXX=g++ PERF=lto reverse-micro
python3 tools/performance/replay.py --reverse "$base/RadiSeq"
python3 tools/performance/stages.py --suite "$suite" --reverse "$base/RadiSeq" \
    --profile "${PROFILE:-standard}" --cpus "${CPUS:-16}" --memory "${MEMORY:-96}" \
    --repeats "${REPEATS:-5}" --out "$out"
python3 tools/performance/reverse_micro.py "$out/micro.csv" --baseline "$base/reverse_micro" \
    --repeats "${REPEATS:-5}"
printf 'Results in %s\n' "$out"
