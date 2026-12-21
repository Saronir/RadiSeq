#!/usr/bin/env bash
# Build a pinned baseline and a single candidate with both explicit SIMD paths.
set -euo pipefail
cd "$(dirname "$0")/../.."
suite=${SUITE:-$HOME/Downloads/RadiSeq-Bench}
out=${1:-integration-results/phase8-$(date +%Y%m%d-%H%M%S)}
jobs=${JOBS:-6}
export P6_BASE_CALL=avx512
[[ ! -e "$out" ]] || { echo "Choose a fresh output directory" >&2; exit 1; }
[[ -r "$suite/bench.py" && -r "$suite/adapters.py" ]] || {
    echo "Set SUITE to the RadiSeq-Bench v1.1 directory" >&2; exit 1;
}
features='avx2 popcnt avx512f avx512bw'
for feature in $features; do
    grep -qw "$feature" /proc/cpuinfo || { echo "Comparison requires $feature" >&2; exit 1; }
done
stages=(phase7 simd256)
refs=(
    ae53f0dde51fb39e755921b1c9071c430643e9c7
    f49b6f0119865c6d1e883e101b011feb5cc23528
)
mkdir -p objects-native
tmp=$(mktemp -d "$PWD/objects-native/p8.XXXXXXXX")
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
    g++ -I"$dir/include" -O3 -std=c++17 -pthread -march=native -ffp-contract=off \
        -flto=auto -ffunction-sections -fdata-sections -Wl,--gc-sections \
        tests/quality_draw_benchmark.cpp "$dir"/source/{fileio,quality_sampler}.cpp \
        -lz -lcrypto -o "$dir/quality_draw_benchmark"
    printf '%s %s\n' "$name" "$ref" >> "$tmp/revisions.txt"
done
ln -s simd256 "$bins/simd512"
printf 'simd512 %s\n' "${refs[1]}" >> "$tmp/revisions.txt"
g++ -I"$dir/include" -O2 -std=c++17 -pthread -ffunction-sections -fdata-sections \
    -Wl,--gc-sections tests/quality_sampler_test.cpp "$dir"/source/{fileio,quality_sampler}.cpp \
    -lz -lcrypto -o "$tmp/quality_sampler_test"
"$tmp/quality_sampler_test"
python3 tools/performance/replay.py --phase8 --bins "$bins"
python3 tools/performance/stages.py --suite "$suite" --phase8 --bins "$bins" \
    --profile "${PROFILE:-standard}" --cpus "${CPUS:-16}" --memory "${MEMORY:-96}" \
    --repeats "${REPEATS:-6}" --out "$out"
cp "$tmp/revisions.txt" "$out/"
g++ --version >"$out/compiler.txt"
python3 tools/performance/draw_micro.py "$out/micro.csv" --phase8 --bins "$bins" --repeats "${REPEATS:-6}"
python3 tools/performance/phase8_summary.py "$out"
printf 'Results in %s\n' "$out"
