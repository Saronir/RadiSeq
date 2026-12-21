#!/usr/bin/env bash
# Build a pinned baseline and a single candidate with three FASTQ modes.
set -euo pipefail
cd "$(dirname "$0")/../.."
suite=${SUITE:-$HOME/Downloads/RadiSeq-Bench}
out=${1:-integration-results/phase9-$(date +%Y%m%d-%H%M%S)}
jobs=${JOBS:-6}
export P6_BASE_CALL=avx512
[[ ! -e "$out" ]] || { echo "Choose a fresh output directory" >&2; exit 1; }
[[ -r "$suite/bench.py" && -r "$suite/adapters.py" ]] || {
    echo "Set SUITE to the RadiSeq-Bench v1.1 directory" >&2; exit 1;
}
if (( ${CPUS:-16} < 5 )); then
    echo "Use at least 5 CPUs to exercise both mate writers" >&2
    exit 1
fi
features='avx2 popcnt avx512f avx512bw'
for feature in $features; do
    grep -qw "$feature" /proc/cpuinfo || { echo "Comparison requires $feature" >&2; exit 1; }
done
stages=(phase8 buffer)
refs=(
    0545fb1603a60bb689dd0057716cd1ce748c0b5b
    2941e0661fff3f9c3c718265f12649e77ad09e01
)
mkdir -p objects-native
tmp=$(mktemp -d "$PWD/objects-native/p9.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
bins=$tmp/bins
for i in "${!stages[@]}"; do
    name=${stages[i]}
    ref=${refs[i]}
    dir=$bins/$name
    mkdir -p "$dir"
    # Every stage is a clean snapshot. Compile and link with identical flags.
    git archive "$ref" source include Makefile.native | tar -x -C "$dir"
    make -C "$dir" -f Makefile.native -j"$jobs" CXX=g++ PERF=lto all
    mv "$dir/objects-native/lto/RadiSeq" "$dir/RadiSeq"
    printf '%s %s\n' "$name" "$ref" >> "$tmp/revisions.txt"
done
for mode in finish split; do
    ln -s buffer "$bins/$mode"
    printf '%s %s\n' "$mode" "${refs[1]}" >> "$tmp/revisions.txt"
done
g++ -I"$dir/include" -O2 -std=c++17 tests/fastq_buffer_test.cpp -o "$tmp/fastq_buffer_test"
"$tmp/fastq_buffer_test"
python3 tools/performance/phase9_stress.py --bins "$bins"
python3 tools/performance/replay.py --phase9 --bins "$bins"
python3 tools/performance/stages.py --suite "$suite" --phase9 --bins "$bins" \
    --profile "${PROFILE:-standard}" --cpus "${CPUS:-16}" --memory "${MEMORY:-96}" \
    --repeats "${REPEATS:-4}" --out "$out"
cp "$tmp/revisions.txt" "$out/"
g++ --version >"$out/compiler.txt"
python3 tools/performance/phase9_summary.py "$out"
printf 'Results in %s\n' "$out"
