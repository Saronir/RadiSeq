#!/usr/bin/env bash
# Build one pinned executable per change. No switches or timers in the hot loop.
set -euo pipefail
cd "$(dirname "$0")/../.."
suite=${SUITE:-$HOME/Downloads/RadiSeq-Bench}
out=${1:-integration-results/phase7-$(date +%Y%m%d-%H%M%S)}
jobs=${JOBS:-6}
export P6_BASE_CALL=${P7_BASE_CALL:-avx512}
[[ ! -e "$out" ]] || { echo "Choose a fresh output directory" >&2; exit 1; }
[[ -r "$suite/bench.py" && -r "$suite/adapters.py" ]] || {
    echo "Set SUITE to the RadiSeq-Bench v1.1 directory" >&2; exit 1;
}
case "$P6_BASE_CALL" in
    avx2|bulk) features='avx2 popcnt' ;;
    avx512) features='avx2 popcnt avx512f avx512bw' ;;
    *) echo "Use P7_BASE_CALL=avx2, bulk or avx512" >&2; exit 1 ;;
esac
for feature in $features; do
    grep -qw "$feature" /proc/cpuinfo || { echo "Comparison requires $feature" >&2; exit 1; }
done
stages=(phase6 scan fast template)
refs=(
    e1788393b3d5f35ce5a334f4f4cbe5f0721f77f9
    4867166b05ae8a935eaf67a7df910d62a6fe525d
    c5c78c06e550d7640408a160b7ed6cdf7f05d078
    cb12cc6ee1d63353e45bb0a3109051310e79ae35
)
mkdir -p objects-native
tmp=$(mktemp -d "$PWD/objects-native/p7.XXXXXXXX")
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
python3 tools/performance/reference_cases.py --bins "$bins"
python3 tools/performance/replay.py --phase7 --bins "$bins"
python3 tools/performance/stages.py --suite "$suite" --phase7 --bins "$bins" \
    --profile "${PROFILE:-standard}" --cpus "${CPUS:-16}" --memory "${MEMORY:-96}" \
    --repeats "${REPEATS:-5}" --out "$out"
cp "$tmp/revisions.txt" "$out/"
g++ --version >"$out/compiler.txt"
python3 tools/performance/reference_startup.py "$out" --suite "$suite"
python3 tools/performance/phase7_summary.py "$out"
printf 'Results in %s\n' "$out"
