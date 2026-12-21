#!/usr/bin/env bash
# Train GCC on a separate reference, then compare two final builds x two samplers.
set -euo pipefail
cd "$(dirname "$0")/../.."
suite=${SUITE:-$HOME/Downloads/RadiSeq-Bench}
out=${1:-integration-results/phase10-$(date +%Y%m%d-%H%M%S)}
jobs=${JOBS:-6}
cpus=${CPUS:-16}
memory=${MEMORY:-96}
repeats=${REPEATS:-4}
profile=${PROFILE:-standard}
ref=181f10f02bcbd775b0b95c23c53a65e4f5e32d59
export P6_BASE_CALL=avx512
unset GCOV_PREFIX GCOV_PREFIX_STRIP
[[ ! -e "$out" ]] || { echo "Choose a fresh output directory" >&2; exit 1; }
[[ -r "$suite/bench.py" && -r "$suite/adapters.py" ]] || {
    echo "Set SUITE to the RadiSeq-Bench v1.1 directory" >&2; exit 1;
}
for feature in avx2 popcnt avx512f avx512bw; do
    grep -qw "$feature" /proc/cpuinfo || { echo "Comparison requires $feature" >&2; exit 1; }
done
python3 - "$cpus" "$jobs" "$repeats" "$memory" "$profile" <<'PY'
import os, sys
cpus,jobs,repeats,memory = map(int,sys.argv[1:5])
if not 5 <= cpus <= len(os.sched_getaffinity(0)) or min(jobs,repeats,memory) < 1:
    sys.exit('Check CPUS (at least 5), JOBS, REPEATS and MEMORY')
if sys.argv[5] not in ('smoke','quick','standard','large'):
    sys.exit('Invalid profile')
PY
mkdir -p objects-native
tmp=$(mktemp -d "$PWD/objects-native/p10.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
bins=$tmp/bins
dir=$tmp/source
mkdir -p "$dir" "$bins/phase9" "$bins/pgo"
git archive "$ref" source include Makefile.native | tar -x -C "$dir"
mk=$PWD/tools/performance/pgo.mk
obj=$dir/objects-native/lto
echo "Building instrumented RadiSeq at $ref"
make -C "$dir" -j"$jobs" -f "$mk" CXX=g++ PGO=generate all 2>&1 | tee "$tmp/generate.log"
python3 tools/performance/train_pgo.py "$tmp/train" --exe "$obj/RadiSeq" \
    --suite "$suite" --cpus "$cpus" --memory "$memory"
cp "$tmp/train/training.json" "$bins/"
# Fresh directory, two training exits, same paths in both compiler passes.
for source in "$dir"/source/*.cpp; do
    module=$(basename "$source" .cpp)
    [[ -s "$obj/$module.gcda" ]] || { echo "Missing profile for $module" >&2; exit 1; }
done
(cd "$obj" && sha256sum ./*.gcda) > "$tmp/profiles.sha256"
echo "Building profile-guided executable"
make -C "$dir" -B -j"$jobs" -f "$mk" CXX=g++ PGO=use all 2>&1 | tee "$tmp/use.log"
cp "$obj/RadiSeq" "$bins/pgo/"
echo "Building matching native LTO control"
make -C "$dir" -B -j"$jobs" -f Makefile.native CXX=g++ PERF=lto all 2>&1 | tee "$tmp/control.log"
cp "$obj/RadiSeq" "$bins/phase9/"
ln -s phase9 "$bins/lto512"
ln -s pgo "$bins/pgo512"
python3 tools/performance/replay.py --phase10 --bins "$bins"
python3 tools/performance/phase9_stress.py --phase10 --bins "$bins"
(cd "$obj" && sha256sum -c --quiet "$tmp/profiles.sha256")
python3 tools/performance/stages.py --suite "$suite" --phase10 --bins "$bins" \
    --profile "$profile" --cpus "$cpus" --memory "$memory" --repeats "$repeats" --out "$out"
mkdir "$out/bin"
cp "$bins/phase9/RadiSeq" "$out/bin/RadiSeq-lto"
cp "$bins/pgo/RadiSeq" "$out/bin/RadiSeq-pgo"
cp "$bins/training.json" "$tmp/profiles.sha256" "$tmp"/*.log "$out/"
printf '%s\n' "$ref" >"$out/revision.txt"
g++ --version >"$out/compiler.txt"
python3 tools/performance/phase10_summary.py "$out"
printf 'Results and machine-specific binaries in %s\n' "$out"
