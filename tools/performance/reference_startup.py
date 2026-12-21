#!/usr/bin/env python3
"""Measure launch through the flushed reference-validation message on pinned builds."""
import argparse
import csv
import json
import os
from pathlib import Path
import random
from statistics import median
import subprocess
import sys
import tempfile
from time import perf_counter

from stages import ERROR_METHOD, PHASE7, check_identity, check_phase6, phase6_env


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('out', type=Path)
    p.add_argument('--suite', type=Path, required=True)
    args = p.parse_args()
    sys.path.insert(0, str(args.suite.resolve()))
    import bench
    from adapters import command

    root = args.out.resolve()
    meta = json.loads((root/'experiment.json').read_text())
    if (bench.digest(root/'synthetic.fa') != meta['reference_sha256'] or
            meta['base_call_method'] != ERROR_METHOD):
        raise ValueError('Experiment input or error method changed')
    for name in PHASE7:
        spec = meta['builds'][name]
        if bench.digest(Path(spec['exe'])) != spec['sha256']:
            raise ValueError(f'Changed executable for {name}')
    cores = ','.join(map(str, meta['cpu_order'][:meta['cpus']]))
    options = meta['options']
    rng = random.Random(730)
    identities, hashes = {}, {}
    times = {s: [] for s in PHASE7}
    with (root/'reference.csv').open('x', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['stage', 'repeat', 'launch_to_validated_ms', 'reference_sha256',
                         'r1_sha256', 'r2_sha256'])
        for rep in range(options['repeats']+1):
            order = list(PHASE7)
            rng.shuffle(order)
            for name in order:
                with tempfile.TemporaryDirectory(dir=root) as base:
                    work = Path(base)/'run'
                    work.mkdir()
                    cmd, env = command('dev', meta['builds'][name], root, work,
                                       meta['cpus'], options['seed']+rep, options)
                    # Limit post-marker output. Do not change the actual reference.
                    cfg = Path(cmd[-1])
                    lines = cfg.read_text().splitlines()
                    key = 'total_read_coverage = '
                    if sum(line.startswith(key) for line in lines) != 1:
                        raise ValueError('Unexpected benchmark config')
                    cfg.write_text(''.join((key+'0.05' if line.startswith(key) else line)+'\n'
                                           for line in lines))
                    phase6_env(env, name)
                    elapsed = None
                    started = perf_counter()
                    with subprocess.Popen(['timeout','300','taskset','-c',cores,*cmd], cwd=work,
                                          env={**os.environ, **env}, stdout=subprocess.PIPE,
                                          stderr=subprocess.STDOUT) as proc:
                        log = []
                        for line in proc.stdout:
                            if b'Successfully validated the reference genome layout' in line:
                                elapsed = 1000*(perf_counter()-started)
                            log.append(line)
                    if proc.returncode or elapsed is None:
                        raise RuntimeError(b''.join(log).decode(errors='replace'))
                    reads = work/'reads'
                    manifest = json.loads((reads/'simulation_manifest.json').read_text())
                    check_phase6(manifest, name)
                    check_identity(manifest, identities, meta['reference_sha256'])
                    pair = [bench.digest(f) for f in sorted(reads.glob('*.fastq'))]
                    if (manifest['status'] != 'complete' or len(pair) != 2 or
                            hashes.setdefault(rep,pair) != pair):
                        raise ValueError(f'Output mismatch at {name} pass {rep}')
                    writer.writerow([name, rep, elapsed, meta['reference_sha256'], *pair])
                    stream.flush()
                    if rep:
                        times[name].append(elapsed)
    for name, values in times.items():
        print(f'{name:8} launch to reference validation {median(values):.2f} ms')


if __name__ == '__main__':
    main()
