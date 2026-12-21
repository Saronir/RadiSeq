#!/usr/bin/env python3
"""Compare plain FASTQ, serial gzip and worker-compressed gzip on identical PE150 jobs."""
import argparse
from datetime import datetime
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
from statistics import median
import subprocess
import sys
import tempfile
import zlib

from phase11 import ENV, ROOT, save_csv
from phase12_review import filesystem

MODES = {'plain': 'finish', 'serial': 'buffer', 'parallel': 'parallel-gzip'}


def digest_mate(path, compressed):
    """Read through EOF to check every gzip member's CRC and length."""
    digest = hashlib.sha256()
    size = 0
    with (gzip.open if compressed else open)(path, 'rb') as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b''):
            digest.update(chunk)
            size += len(chunk)
    if not size:
        raise ValueError(f'Empty mate {path}')
    return size, digest.hexdigest()


def audit(bench, work, root, stage, meta, seed):
    compressed = stage != 'plain'
    folder = work.parent
    src = work/'reads/simulation_manifest.json'
    shutil.copyfile(src, folder/src.name)
    m = json.loads(src.read_text())
    expected = dict(status='complete', fastq_mode=MODES[stage], compression=compressed,
                    effective_seed=seed, thread_budget=len(meta['cpus']), paired_end=True,
                    read_length=150, executable_sha256=meta['build']['sha256'],
                    quality_sampler='indexed', base_call_method='avx512', reverse_complement='avx2')
    if (any(m[k] != v for k, v in expected.items()) or
            sum(m['reads_per_cell']) != 2*meta['pairs'] or
            m['reference_identity']['reference_sha256'] != meta['reference_sha256'] or
            int(m['parameter_assignments']['gzip_compression_level']) != meta['level']):
        raise ValueError(f'Unexpected settings or count in {folder}')
    paths = sorted((work/'reads').glob('*.fastq*'))
    suffix = '.fastq.gz' if compressed else '.fastq'
    if len(paths) != 2 or any(not p.name.endswith(f'_R{i}{suffix}') for i, p in enumerate(paths, 1)):
        raise ValueError(f'Expected two FASTQ mates in {folder}')
    if not compressed:
        info = bench.validate(root, work, meta['pairs'], 'dev')
        if (info['pairs'] != meta['pairs'] or info['header_differences'] or info['sampled'] <= 0
                or info['anchored'] < 0.25*info['sampled'] or not 0.9 <= info['inward_fraction'] <= 1):
            raise ValueError(f'Plain FASTQ audit failed in {folder}')
    result = dict(fastq_bytes=sum(p.stat().st_size for p in paths))
    for i, path in enumerate(paths, 1):
        size, sha = digest_mate(path, compressed)
        result[f'r{i}_bytes'] = size
        result[f'r{i}_sha256'] = sha
    return result


def trial(bench, adapters, root, meta, stage, rep, index):
    seed = meta['options']['seed'] + rep
    folder = root/f'{index:02d}-{stage}'
    folder.mkdir()
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        work = Path(tmp)
        argv, env = adapters.command('dev', meta['build'], root, work, len(meta['cpus']),
                                     seed, meta['options'])
        cfg = Path(argv[1])
        settings = cfg.read_text()
        marker = 'compress_output = False\n'
        if settings.count(marker) != 1 or 'gzip_compression_level' in settings:
            raise ValueError('Unexpected RadiSeq-Bench v1.1 parameters')
        cfg.write_text(settings.replace(marker, f"compress_output = {stage != 'plain'}\n")
                       + f"gzip_compression_level = {meta['level']}\n")
        env.update(ENV)
        env['RADISEQ_FASTQ_MODE'] = MODES[stage]
        cmd = ['taskset', '-c', ','.join(map(str, meta['cpus'])), *argv]
        bench.dump(folder/'command.json', dict(argv=cmd, environment=env, cwd=str(work)))
        log = folder/'process.log'
        stats = bench.measure(cmd, work, env, log, 7200)
        if stats['exit_code']:
            raise RuntimeError(f"Process failed. See {log}\n{log.read_text()[-500:]}")
        result = audit(bench, work, root, stage, meta, seed)
        mbps = 300*meta['pairs']/1e6/stats['wall_s']
        row = dict(stage=stage, repeat=rep, seed=seed, pairs=meta['pairs'], mbps=mbps,
                   level=meta['level'] if stage != 'plain' else None, **stats, **result)
        bench.dump(folder/'result.json', row)
        return row


def verify(rows):
    if len(rows) != len(MODES) or {r['stage'] for r in rows} != set(MODES):
        raise ValueError('Missing or duplicate output mode')
    for key in ('seed', 'repeat', 'pairs', 'r1_bytes', 'r2_bytes', 'r1_sha256', 'r2_sha256'):
        if len({r[key] for r in rows}) != 1:
            raise ValueError(f'Mismatch in {key} for seed {rows[0]["seed"]}')
    for row in rows:
        row['size_pct'] = 100 * row['fastq_bytes'] / (row['r1_bytes'] + row['r2_bytes'])


def summarize(rows):
    print('\nMedians excluding warmups. GB uses actual output bytes.')
    print('mode        Mbp/s   wall s    CPU s   cores   RSS MiB      GB    % plain   vs serial')
    summary = []
    for name in MODES:
        group = [r for r in rows if r['repeat'] and r['stage'] == name]
        summary.append(dict(stage=name, rounds=len(group), **{
            k: median(r[k] for r in group) for k in
            ('mbps', 'wall_s', 'cpu_s', 'mean_cores', 'maxrss_mib', 'fastq_bytes', 'size_pct')}))
    base = next(r for r in summary if r['stage'] == 'serial')
    for r in summary:
        r['speedup'] = r['mbps']/base['mbps']
        print(f"{r['stage']:9} {r['mbps']:7.2f} {r['wall_s']:8.3f} {r['cpu_s']:8.3f} "
              f"{r['mean_cores']:7.2f} {r['maxrss_mib']:9.1f} {r['fastq_bytes']/1e9:7.3f} "
              f"{r['size_pct']:9.2f} {r['speedup']:10.2f}x")
    print('Both decoded mates matched audited plain FASTQ for every seed.')
    if base['rounds'] == 1:
        print('Single timed round. Use --rounds 3 --warmup for a repeated comparison.')
    return summary


def run(args):
    suite = args.suite.resolve()
    sys.path.insert(0, str(suite))
    import adapters
    import bench
    adapters.PROFILES['sustained'] = (120, 80)
    cpus = bench.cpu_order()[:args.cpus]
    if not 6 <= args.cpus == len(cpus):
        raise ValueError('Need at least six available logical CPUs for this comparison')
    mb, depth = adapters.PROFILES[args.profile]
    pairs = mb*1_000_000*depth//300
    parent = ROOT/'integration-results'
    parent.mkdir(exist_ok=True)
    if shutil.disk_usage(parent).free < pairs*850 + mb*8_000_000 + 250_000_000:
        raise ValueError('Insufficient space for a single trial')
    out = parent/datetime.now().strftime('phase15-%Y%m%d-%H%M%S-%f')
    out.mkdir()
    spec = dict(exe=str(ROOT/'objects-native/lto/RadiSeq'), data=str(ROOT/'radiSeqData'),
                version=subprocess.check_output(['git','rev-parse','HEAD'], cwd=ROOT, text=True).strip())
    opts = dict(profile=args.profile, memory=96, seed=424242)
    adapters.inputs(out, args.profile, opts['seed'])
    names = list(MODES)
    schedule = [(rep, names[(rep-1)%len(names):]+names[:(rep-1)%len(names)])
                for rep in range(1, args.rounds+1)]
    if args.warmup:
        schedule.insert(0, (0, names))
    meta = dict(options=opts, pairs=pairs, cpus=cpus, level=args.level, schedule=schedule,
                reference_sha256=bench.digest(out/'synthetic.fa'), filesystem=filesystem(out),
                build=bench.check({'dev':spec}, ['dev'])['dev'])
    bench.dump(out/'experiment.json', meta)
    print(f'{mb} Mb, {depth}x, {pairs:,} pairs, {len(cpus)} CPUs, gzip level {args.level}. Output {out}',
          flush=True)
    rows = []
    for rep, order in schedule:
        batch = []
        for stage in order:
            i = len(rows) + len(batch) + 1
            print(f"[{i}/{len(names)*len(schedule)}] {stage} pass {rep or 'warmup'}", flush=True)
            row = trial(bench, adapters, out, meta, stage, rep, i)
            batch.append(row)
            print(f"  {row['wall_s']:.3f} s  {row['mbps']:.2f} Mbp/s  "
                  f"{row['fastq_bytes']/1e9:.3f} GB", flush=True)
        verify(batch)
        print('  PASS both mate hashes and plain FASTQ audit', flush=True)
        rows.extend(batch)
        save_csv(out/'trials.csv', rows)
    save_csv(out/'summary.csv', summarize(rows))
    print(f'Results in {out}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--suite', type=Path, default=Path.home()/'Downloads/RadiSeq-Bench')
    parser.add_argument('--profile', choices=('smoke','quick','standard','sustained'), default='quick')
    parser.add_argument('--cpus', type=int, default=min(16, len(os.sched_getaffinity(0))))
    parser.add_argument('--level', type=int, choices=range(10), default=3)
    parser.add_argument('--rounds', type=int, default=1)
    parser.add_argument('--warmup', action='store_true')
    args = parser.parse_args()
    if args.rounds < 1 or not (args.suite/'bench.py').is_file():
        parser.error('Set --suite to RadiSeq-Bench v1.1 and use at least one timed round')
    try:
        run(args)
    except (KeyError, ValueError, RuntimeError, OSError, EOFError, zlib.error, subprocess.CalledProcessError) as e:
        parser.error(str(e))
