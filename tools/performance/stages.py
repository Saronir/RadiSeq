#!/usr/bin/env python3
"""Time matched RadiSeq builds with RadiSeq-Bench v1.1 and verify both FASTQs."""
import argparse
import csv
import json
from itertools import permutations
import os
from pathlib import Path
import platform
import random
import shutil
from statistics import median
import sys

ROOT = Path(__file__).resolve().parents[2]
PHASE6 = dict(phase5='avx2', load='avx2', direct='avx2', buckets='indexed', tickets='indexed')
PHASE7 = dict.fromkeys(('phase6','scan','fast','template'), 'indexed')
PHASE8 = dict(phase7='indexed', simd256='simd256', simd512='simd512')
PHASE9 = dict.fromkeys(('phase8','buffer','finish','split'), 'indexed')
PHASE10 = dict(phase9='indexed', pgo='indexed', lto512='simd512', pgo512='simd512')
PHASE12 = dict.fromkeys(('control','deep','fd','batch'), 'indexed')
MODES12 = dict(control='finish', deep='finish', fd='fd', batch='batch')
PHASES = dict(phase6=PHASE6, phase7=PHASE7, phase8=PHASE8, phase9=PHASE9, phase10=PHASE10, phase12=PHASE12)
SAMPLERS = {k: v for methods in PHASES.values() for k, v in methods.items()}
ERROR_METHOD = os.environ.get('P6_BASE_CALL','avx2')


def phase6_env(env, name):
    if name in PHASE12:
        env['RADISEQ_FASTQ_MODE'] = MODES12[name]
    elif name in PHASE10:
        env['RADISEQ_FASTQ_MODE'] = 'finish'
    elif name in PHASE9:
        env['RADISEQ_FASTQ_MODE'] = 'buffer' if name == 'phase8' else name
    env.update(RADISEQ_QUALITY_SAMPLER=SAMPLERS[name], RADISEQ_REVERSE_COMPLEMENT='avx2',
               RADISEQ_BASE_CALL=ERROR_METHOD)


def check_phase6(manifest, name):
    if (manifest.get('quality_sampler') != SAMPLERS[name] or
            manifest.get('reverse_complement') != 'avx2' or
            manifest.get('base_call_method') != ERROR_METHOD):
        raise ValueError(f'Unexpected configuration for {name}')


def check_output_mode(manifest, name, paired, cpus, compressed=False):
    expected = 'finish' if name in PHASE10 else name
    if name in PHASE12:
        expected = MODES12[name] if cpus>=5 and not compressed else 'finish'
        if not paired or cpus==1:
            expected = 'buffer'
    elif name == 'phase8':
        expected = None
    elif not paired or cpus == 1:
        expected = 'buffer'
    elif name == 'split' and cpus < 5:
        expected = 'finish'
    if manifest.get('fastq_mode') != expected:
        raise ValueError(f'Unexpected output mode for {name} at {cpus} CPUs')


def check_identity(manifest, identities, digest):
    identity = manifest['reference_identity']
    if identity['reference_sha256'] != digest or identities.setdefault(digest, identity) != identity:
        raise ValueError('Raw reference digest or ordered chromosome identity changed')


STAGES = ('base', 'native', 'lto', 'encode', 'buffers', 'ids')


def configure12(bench):
    """Override the two queue settings only in the per-trial file, before timing."""
    original=bench.command
    def command(tool,spec,root,work,budget,seed,options):
        argv,env=original(tool,spec,root,work,budget,seed,options)
        if spec['version']=='deep':
            path=Path(argv[1])
            text=path.read_text()
            marker='max_inflight_blocks = 0\n'
            if text.count(marker)!=1 or 'output_queue_capacity' in text:
                raise ValueError('Unexpected RadiSeq-Bench parameters')
            path.write_text(text.replace(marker,'max_inflight_blocks = 96\noutput_queue_capacity = 96\n'))
        return argv,env
    bench.command=command


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--suite', type=Path, default=Path.home()/'Downloads/RadiSeq-Bench')
    parser.add_argument('--bins', type=Path, default=ROOT/'objects-native/stages')
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--profile', choices=('smoke','quick','standard','large','sustained'), default='quick')
    parser.add_argument('--cpus', type=int, default=min(16, len(os.sched_getaffinity(0))))
    parser.add_argument('--repeats', type=int, default=3)
    parser.add_argument('--memory', type=int, default=96)
    comparison = parser.add_mutually_exclusive_group()
    for phase in PHASES:
        comparison.add_argument('--'+phase, action='store_true')
    comparison.add_argument('--errors', type=Path, metavar='PHASE4_BINARY')
    comparison.add_argument('--reverse', type=Path, metavar='PHASE3_BINARY',
                           help='Compare phase 3 scalar, AVX2 and AVX-512 with fixed AVX2 quality')
    comparison.add_argument('--samplers', type=Path, metavar='PHASE2_BINARY',
                        help='Compare this baseline with AVX2 and Walker in the current LTO build')
    args = parser.parse_args()
    stages = ('binary','avx2','alias') if args.samplers else STAGES
    if args.reverse:
        stages = ('scalar','avx2','avx512')
    methods = next((m for phase,m in PHASES.items() if getattr(args,phase)), None)
    if methods:
        stages = tuple(methods)
        identities = {}
    if args.errors:
        stages = ('phase4','bulk','avx2','avx512')
    sys.path.insert(0, str(args.suite.resolve()))
    import bench
    from adapters import inputs, PROFILES
    if args.profile=='sustained':
        PROFILES['sustained']=(120,80)
    if args.phase12:
        if args.cpus<5:
            parser.error('Phase 12 requires at least five CPUs')
        configure12(bench)
    cpus = bench.cpu_order()
    if not 1 <= args.cpus <= len(cpus) or args.repeats < 1 or args.memory < 1:
        parser.error('Invalid CPU, repeat or memory setting')
    out = args.out.resolve()
    if out.exists():
        parser.error('Choose a fresh output directory')
    mb, depth = PROFILES[args.profile]
    pairs = mb * 1000000 * depth // 300
    builds = {}
    for name in stages:
        exe = args.bins/name/'RadiSeq'
        if args.samplers:
            exe = args.samplers if name == 'binary' else ROOT/'objects-native/lto/RadiSeq'
        if args.reverse:
            exe = args.reverse if name == 'scalar' else ROOT/'objects-native/lto/RadiSeq'
        if args.errors:
            exe = args.errors if name == 'phase4' else ROOT/'objects-native/lto/RadiSeq'
        spec = dict(exe=str(exe.resolve()),
                    data=str(ROOT/'radiSeqData'), version=name)
        builds[name] = bench.check({'dev': spec}, ['dev'])['dev']
    out.mkdir(parents=True)
    if shutil.disk_usage(out).free < pairs*850 + mb*8000000 + 250000000:
        parser.error('Insufficient space for a trial')
    inputs(out, args.profile, 424242)
    options = dict(profile=args.profile, memory=args.memory, seed=424242,
                   timeout=3600, keep=True, repeats=args.repeats, warmups=1)
    meta = dict(options=options, cpu_order=cpus, pairs=pairs, builds=builds,
                reference_sha256=bench.digest(out/'synthetic.fa'), system=platform.platform(),
                cpu=next((s.split(':',1)[1].strip() for s in Path('/proc/cpuinfo').read_text()
                          .splitlines() if s.startswith('model name')), 'unknown'))
    if args.reverse:
        meta['quality_sampler'] = 'avx2'
        meta['phase3_baseline'] = '2b4e72c678d395d3f0c1210fca8af09e9a0ce6ea'
    if args.errors:
        meta.update(quality_sampler='avx2', reverse_complement='avx2',
                    phase4_baseline='26eae2938217da80de65be91fc1f472fffd5c6d3')
    if methods:
        meta.update(quality_samplers=methods, reverse_complement='avx2', base_call_method=ERROR_METHOD,
                    order_seed=83)
    if args.phase12:
        meta.update(fastq_modes=MODES12,queue_overrides={'deep':96})
        if builds['control']['sha256']!=builds['deep']['sha256'] or builds['fd']['sha256']!=builds['batch']['sha256']:
            raise ValueError('Phase 12 expects two matched binary pairs')
    if args.phase10:
        meta['fastq_modes'] = dict.fromkeys(stages,'finish')
        meta['pgo'] = {s: s.startswith('pgo') for s in stages}
        training = json.loads((args.bins/'training.json').read_text())
        if (training['reference_sha256'] == meta['reference_sha256'] or
                options['seed'] <= training['seed'] <= options['seed']+args.repeats):
            raise ValueError('Training reference or seed reused in timed comparison')
        meta['training'] = training
        sha = {s: build['sha256'] for s,build in builds.items()}
        if (sha['phase9'] != sha['lto512'] or sha['pgo'] != sha['pgo512']
                or sha['phase9'] == sha['pgo'] or training['instrumented_sha256'] in sha.values()):
            raise ValueError('Expected distinct LTO and PGO binaries without instrumentation')
    if args.phase9:
        meta['fastq_modes'] = {s: ('legacy' if s == 'phase8' else s) for s in stages}
    order = random.Random(83)
    schedule = []
    rotations = []
    for rep in range(args.repeats+1):
        if (args.phase9 or args.phase10 or args.phase12) and rep:
            # Each configuration occupies each position once. Each ordered
            # pair of neighbors appears once within four complete rounds.
            if not rotations:
                labels = list(stages)
                order.shuffle(labels)
                rotations = [[labels[(k+j)%4] for j in (0,1,3,2)] for k in range(4)]
                order.shuffle(rotations)
            block = rotations.pop()
        elif args.phase8 and rep:
            if not rotations:
                rotations = list(permutations(stages))
                order.shuffle(rotations)
            block = rotations.pop()
        else:
            block = list(stages)
            order.shuffle(block)
        schedule.extend((name,rep) for name in block)
    bench.dump(out/'experiment.json', dict(meta, schedule=schedule, cpus=args.cpus))
    hashes = {}
    rates = {s: [] for s in stages}
    fields = ('stage repeat seed cpus wall_s cpu_s mean_cores maxrss_mib pairs mbps '
              'r1_sha256 r2_sha256 mean_q q30_fraction gc_fraction header_differences '
              'sampled anchored inward_fraction fastq_bytes').split()
    with (out/'trials.csv').open('x', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction='ignore')
        writer.writeheader()
        for idx,(name,rep) in enumerate(schedule,1):
            meta['tools'] = {'dev':builds[name]}
            if args.samplers:
                os.environ['RADISEQ_QUALITY_SAMPLER'] = name
                os.environ['RADISEQ_REVERSE_COMPLEMENT'] = 'scalar'
            if args.reverse:
                os.environ['RADISEQ_QUALITY_SAMPLER'] = 'avx2'
                os.environ['RADISEQ_REVERSE_COMPLEMENT'] = name
            if args.errors:
                os.environ['RADISEQ_QUALITY_SAMPLER'] = 'avx2'
                os.environ['RADISEQ_REVERSE_COMPLEMENT'] = 'avx2'
                os.environ['RADISEQ_BASE_CALL'] = 'scalar' if name=='phase4' else name
            else:
                os.environ['RADISEQ_BASE_CALL'] = 'scalar'
            if methods:
                phase6_env(os.environ, name)
            row = bench.trial(out, meta, 'dev', args.cpus, rep, idx)
            folder = out/'trials'/row['id']
            if row['status'] != 'ok' or row['pairs'] != pairs:
                raise RuntimeError(f"{folder}: {row['error'] or 'incorrect pair count'}")
            payload = folder/'payload'
            paths = sorted(payload.rglob('*.fastq'))
            r1,r2 = (bench.digest(p) for p in paths)
            if args.samplers:
                manifest = json.loads((folder/'simulation_manifest.json').read_text())
                # The pinned phase 2 executable predates this manifest field.
                if manifest.get('quality_sampler', 'binary') != name:
                    raise RuntimeError(f'{folder}: sampler selection mismatch')
            if args.reverse:
                manifest = json.loads((folder/'simulation_manifest.json').read_text())
                if (manifest.get('quality_sampler') != 'avx2' or
                        manifest.get('reverse_complement', 'scalar') != name):
                    raise RuntimeError(f'{folder}: unexpected quality or reverse-complement method')
            if args.errors:
                manifest = json.loads((folder/'simulation_manifest.json').read_text())
                if (manifest['quality_sampler'] != 'avx2' or manifest['reverse_complement'] != 'avx2'
                        or manifest.get('base_call_method','phase4') != name):
                    raise RuntimeError(f'{folder}: unexpected method')
            if methods:
                manifest = json.loads((folder/'simulation_manifest.json').read_text())
                check_phase6(manifest, name)
                if (args.phase10 or args.phase12) and (manifest['executable_sha256'] != builds[name]['sha256']
                                     or manifest['status'] != 'complete'):
                    raise ValueError(f'Wrong binary or incomplete run for {name}')
                if args.phase9 or args.phase10 or args.phase12:
                    check_output_mode(manifest, name, True, args.cpus)
                if args.phase12:
                    settings=manifest['parameter_assignments']
                    for key in ('max_inflight_blocks','output_queue_capacity'):
                        if int(settings[key]) != (96 if name=='deep' else 0):
                            raise ValueError(f'{key} not applied for {name}')
                if not args.phase6:
                    check_identity(manifest, identities, meta['reference_sha256'])
            if name != 'alias' and hashes.setdefault(rep, (r1,r2)) != (r1,r2):
                raise RuntimeError(f'{folder}: FASTQ mismatch in pass {rep}')
            writer.writerow(dict(row, stage=name, r1_sha256=r1, r2_sha256=r2))
            stream.flush()
            print(f"{idx}/{len(schedule)} {name:8} pass {rep}: {row['mbps']:.2f} Mbp/s", flush=True)
            if rep:
                rates[name].append(row['mbps'])
            shutil.rmtree(payload)
    baseline = previous = median(rates[stages[0]])
    with (out/'summary.csv').open('x', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['stage','median_mbps','min_mbps','max_mbps','step_pct','vs_base_pct'])
        for name, values in rates.items():
            speed = median(values)
            writer.writerow([name, speed, min(values), max(values),
                             100*(speed/previous-1), 100*(speed/baseline-1)])
            print(f'{name:8} {speed:7.2f} Mbp/s, {100*(speed/baseline-1):+.2f}% vs {stages[0]}')
            previous = speed


if __name__ == '__main__':
    main()
