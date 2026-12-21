#!/usr/bin/env python3
"""Collect one shared GCC profile with both quality paths on a separate input."""
import argparse
import json
import os
from pathlib import Path
import shutil
import sys
from stages import ROOT, check_identity


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('work', type=Path)
    p.add_argument('--exe', type=Path, required=True)
    p.add_argument('--suite', type=Path, required=True)
    p.add_argument('--cpus', type=int, required=True)
    p.add_argument('--memory', type=int, required=True)
    a = p.parse_args()
    sys.path.insert(0, str(a.suite.resolve()))
    import bench
    from adapters import inputs, PROFILES
    cpus = bench.cpu_order()
    if not 5 <= a.cpus <= len(cpus) or a.memory < 1:
        p.error('Check CPU affinity, budget and segment memory')
    work = a.work.resolve()
    work.mkdir()
    seed = 910731
    profile = 'smoke'
    mb, depth = PROFILES[profile]
    inputs(work, profile, seed)
    meta = dict(options=dict(profile=profile, seed=seed, memory=a.memory,
                             timeout=900, keep=True, repeats=1, warmups=0),
                cpu_order=cpus, pairs=mb*1000000*depth//300,
                reference_sha256=bench.digest(work/'synthetic.fa'),
                tools=bench.check({'dev': dict(exe=str(a.exe.resolve()),
                                 data=str(ROOT/'radiSeqData'),version='training')}, ['dev']))
    identities = {}
    hashes = {}
    for idx, sampler in enumerate(('indexed','simd512'),1):
        os.environ.update(RADISEQ_FASTQ_MODE='finish', RADISEQ_QUALITY_SAMPLER=sampler,
                          RADISEQ_REVERSE_COMPLEMENT='avx2', RADISEQ_BASE_CALL='avx512')
        print(f'Training {sampler}, {mb} Mb at {depth}x, excluded from timing',flush=True)
        row = bench.trial(work,meta,'dev',a.cpus,0,idx)
        d = work/'trials'/row['id']
        log = (d/'process.log').read_text(errors='replace')
        if (row['status'] != 'ok' or row['pairs'] != meta['pairs']
                or 'libgcov profiling error' in log):
            raise RuntimeError(f"{row['error']}\n{log[-3000:]}")
        manifest = json.loads((d/'simulation_manifest.json').read_text())
        check_identity(manifest,identities,meta['reference_sha256'])
        if (manifest['quality_sampler'],manifest['fastq_mode'],manifest['base_call_method'],
                manifest['reverse_complement'],manifest['status']) != (sampler,'finish','avx512','avx2','complete'):
            raise ValueError('Unexpected training configuration')
        paths = sorted((d/'payload').rglob('*.fastq'))
        hashes[sampler] = [bench.digest(f) for f in paths]
        if len(paths)!=2 or hashes[sampler]!=hashes['indexed']:
            raise ValueError('Training FASTQs differ between samplers')
        shutil.rmtree(d/'payload')
    bench.dump(work/'training.json',dict(seed=seed,mb=mb,depth=depth,pairs=meta['pairs'],
               cpus=a.cpus, reference_sha256=meta['reference_sha256'],fastq_sha256=hashes,
               instrumented_sha256=meta['tools']['dev']['sha256']))


if __name__ == '__main__':
    main()
