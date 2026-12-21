#!/usr/bin/env bash
# Compare queue depth and ordered writes at the same PE150 job boundaries.
set -euo pipefail
cd "$(dirname "$0")/../.."
suite=${SUITE:-$HOME/Downloads/RadiSeq-Bench}
out=${1:-integration-results/phase12-$(date +%Y%m%d-%H%M%S)}
jobs=${JOBS:-5}
profile=${PROFILE:-sustained}
repeats=${REPEATS:-4}
cpus=${CPUS:-16}
export P6_BASE_CALL=avx512
[[ ! -e "$out" ]] || { echo "Choose a fresh output directory" >&2; exit 1; }
[[ -r "$suite/bench.py" && -r "$suite/adapters.py" ]] || {
    echo "Set SUITE to the RadiSeq-Bench v1.1 directory" >&2; exit 1;
}
[[ $cpus =~ ^[0-9]+$ && $jobs =~ ^[1-9][0-9]*$ && $repeats =~ ^[1-9][0-9]*$ ]] && ((cpus>=5 && cpus<=$(nproc))) || {
    echo "Check CPUS (5 to nproc), JOBS and REPEATS" >&2; exit 1;
}
for feature in avx2 popcnt avx512f avx512bw; do
    grep -qw "$feature" /proc/cpuinfo || { echo "Comparison requires $feature" >&2; exit 1; }
done
case "$profile" in
    sustained) echo "80x, approximately $((90*(1+repeats))) GB total FASTQ writes, one trial retained at a time" ;;
    smoke|quick|standard) ;;
    *) echo "Choose smoke, quick, standard or sustained" >&2; exit 1 ;;
esac
mkdir -p objects-native
tmp=$(mktemp -d "$PWD/objects-native/p12.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
bins=$tmp/bins
build_writer() {
    local name=$1 ref=$2 dir=$bins/$1
    mkdir -p "$dir"
    git archive "$ref" source include Makefile.native | tar -x -C "$dir"
    make -s -C "$dir" -f Makefile.native -j"$jobs" CXX=g++ PERF=lto all
    mv "$dir/objects-native/lto/RadiSeq" "$dir/RadiSeq"
    printf '%s %s\n' "$name" "$ref" >> "$tmp/revisions.txt"
}
build_writer control 7ec62013523193c945d5a9f2d7dfcd9fd793f078
build_writer fd 3036be6c17dcef68f770db03af63ef356d3927f7
ln -s control "$bins/deep"
ln -s fd "$bins/batch"
g++ -I"$bins/fd/include" -O2 -std=c++17 tests/fastq_writev_test.cpp -o "$tmp/writev_test"
"$tmp/writev_test"
python3 tools/performance/phase9_stress.py --phase12 --bins "$bins"
python3 tools/performance/replay.py --phase12 --bins "$bins"
python3 tools/performance/stages.py --suite "$suite" --phase12 --bins "$bins" \
    --profile "$profile" --cpus "$cpus" --memory 96 --repeats "$repeats" --out "$out"
cp "$tmp/revisions.txt" "$out/"
g++ --version >"$out/compiler.txt"
python3 tools/performance/phase9_summary.py "$out"
printf 'Results in %s\n' "$out"
