#!/usr/bin/env bash
# Linux comparison for the AVX-512 base-call path used on the 7700X.
set -euo pipefail
cd "$(dirname "$0")/../.."
if [[ ${1:-} == --help || ${1:-} == -h ]]; then
    exec python3 tools/performance/phase15.py --help
fi
jobs=${JOBS:-5}
[[ $jobs =~ ^[1-9][0-9]*$ ]] || { echo 'Use a positive JOBS count' >&2; exit 1; }
for flag in avx2 popcnt avx512f avx512bw; do
    grep -qw "$flag" /proc/cpuinfo || { echo "Benchmark requires $flag" >&2; exit 1; }
done
make -s -f Makefile.native PERF=lto CXX=g++ -j"$jobs" all
exec python3 tools/performance/phase15.py --suite "${SUITE:-$HOME/Downloads/RadiSeq-Bench}" "$@"
