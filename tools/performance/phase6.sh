#!/usr/bin/env bash
# Build one pinned executable per change. No switches or timers in the hot loop.
set -euo pipefail
cd "$(dirname "$0")/../.."
suite=${SUITE:-$HOME/Downloads/RadiSeq-Bench}
out=${1:-integration-results/phase6-$(date +%Y%m%d-%H%M%S)}
jobs=${JOBS:-6}
export P6_BASE_CALL=${P6_BASE_CALL:-avx2}
[[ ! -e "$out" ]] || { echo "Choose a fresh output directory" >&2; exit 1; }
[[ -r "$suite/bench.py" && -r "$suite/adapters.py" ]] || {
    echo "Set SUITE to the RadiSeq-Bench v1.1 directory" >&2; exit 1;
}
case "$P6_BASE_CALL" in
    avx2|bulk) features='avx2 popcnt' ;;
    avx512) features='avx2 popcnt avx512f avx512bw' ;;
    *) echo "Use P6_BASE_CALL=avx2, bulk or avx512" >&2; exit 1 ;;
esac
for feature in $features; do
    grep -qw "$feature" /proc/cpuinfo || { echo "Comparison requires $feature" >&2; exit 1; }
done
stages=(phase5 load direct buckets tickets)
refs=(
    918565d434c2e113e1919f73992ef826c109640e
    ed475b2640405b89ffdfcb98fac54f9c40ac4c8c
    a89abebef715ca5f97361a6adab28352d17b23c7
    db6545442eca756e04e634914f2d98c1d70911b6
    e1788393b3d5f35ce5a334f4f4cbe5f0721f77f9
)
mkdir -p objects-native
tmp=$(mktemp -d "$PWD/objects-native/p6.XXXXXXXX")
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
    if [[ $name != load ]]; then
        g++ -I"$dir/include" -O3 -std=c++17 -pthread -march=native -ffp-contract=off \
            -flto=auto -ffunction-sections -fdata-sections -Wl,--gc-sections \
            tests/quality_draw_benchmark.cpp "$dir"/source/{fileio,quality_sampler}.cpp \
            -lz -lcrypto -o "$dir/quality_draw_benchmark"
    fi
    printf '%s %s\n' "$name" "$ref" >> "$tmp/revisions.txt"
done
# Check the pinned candidate against the CDF and standard MT19937 oracle.
g++ -I"$dir/include" -O2 -std=c++17 -pthread -ffunction-sections -fdata-sections \
    -Wl,--gc-sections tests/quality_sampler_test.cpp "$dir"/source/{fileio,quality_sampler}.cpp \
    -lz -lcrypto -o "$tmp/quality_sampler_test"
"$tmp/quality_sampler_test"
python3 tools/performance/replay.py --phase6 --bins "$bins"
python3 tools/performance/stages.py --suite "$suite" --phase6 --bins "$bins" \
    --profile "${PROFILE:-standard}" --cpus "${CPUS:-16}" --memory "${MEMORY:-96}" \
    --repeats "${REPEATS:-5}" --out "$out"
cp "$tmp/revisions.txt" "$out/"
g++ --version >"$out/compiler.txt"
python3 tools/performance/draw_micro.py "$out/micro.csv" --bins "$bins" --repeats "${REPEATS:-5}"
if [[ ${SAMPLE:-1} == 1 ]]; then
    python3 tools/performance/profile6.py "$out" --bins "$bins" --suite "$suite"
fi
printf 'Results in %s\n' "$out"
