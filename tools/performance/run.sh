#!/usr/bin/env bash
# All six phase builds. Nothing installed by RadiSeq-Bench is replaced.
set -euo pipefail
cd "$(dirname "$0")/../.."
suite=${SUITE:-$HOME/Downloads/RadiSeq-Bench}
[[ -r "$suite/bench.py" && -r "$suite/adapters.py" ]] || {
    echo "Set SUITE to the RadiSeq-Bench v1.1 directory" >&2
    exit 1
}
out=${1:-integration-results/phases-$(date +%Y%m%d-%H%M%S)}
[[ ! -e "$out" ]] || { echo "Choose a fresh output directory" >&2; exit 1; }
bash tools/performance/build_stages.sh
python3 tools/performance/replay.py
python3 tools/performance/stages.py --suite "$suite" --profile "${PROFILE:-standard}" \
    --cpus "${CPUS:-16}" --repeats "${REPEATS:-3}" --memory "${MEMORY:-96}" --out "$out"
