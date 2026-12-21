#!/usr/bin/env bash
# Generate a flat profile using an instrumented, single-worker build.
set -euo pipefail
cd "$(dirname "$0")/../.."
suite=${SUITE:-$HOME/Downloads/RadiSeq-Bench}
out=${1:-integration-results/profile-$(date +%Y%m%d-%H%M%S)}
command -v gprof >/dev/null
make -f Makefile.native -j"${JOBS:-6}" PERF=profile CXX=g++ all
mkdir -p "$(dirname "$out")"
mkdir "$out"
out=$(realpath "$out")
export RADISEQ_DATA_DIR="$PWD/radiSeqData"
exe="$PWD/objects-native/profile/RadiSeq"
PYTHONPATH="$suite" python3 - "$out" "$exe" <<'PY'
from pathlib import Path
import subprocess
import sys
import os
import tempfile
import adapters
out = Path(sys.argv[1])
with tempfile.TemporaryDirectory(dir=out) as tmp:
    root = Path(tmp)
    work = root/'payload'
    work.mkdir()
    adapters.inputs(root, 'smoke', 424242)
    spec = dict(exe=sys.argv[2], data=os.environ['RADISEQ_DATA_DIR'])
    cmd, env = adapters.command('dev',spec,root,work,1,424242,dict(profile='smoke', memory=96))
    cfg = root/'parameters.txt'
    cfg.write_text(cfg.read_text().replace('total_read_coverage = 2\n','total_read_coverage = 12\n'))
    with (out/'run.log').open('w') as log:
        subprocess.run(cmd, cwd=out, env={**os.environ, **env}, stdout=log,
                       stderr=subprocess.STDOUT, check=True)
PY
gprof -p "$exe" "$out/gmon.out" >"$out/profile.txt"
head -n 16 "$out/profile.txt" | cut -c1-120
