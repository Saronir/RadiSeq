#!/usr/bin/env python3
"""Time RadiSeq and NGSNGS at process exit and after the same FASTQ sync."""
import argparse
from datetime import datetime
import json
import os
from pathlib import Path
import shutil
import stat
from statistics import median
import subprocess as sp
import sys
import tempfile
from time import perf_counter

from phase11 import ENV, ROOT, save_csv
from phase12_review import filesystem, matched, read, select


CONTROL = '7ec62013523193c945d5a9f2d7dfcd9fd793f078'
TOOLS = ('dev', 'ngsngs')


def build(src, jobs):
    """Build the uninstrumented Phase 12 control outside the working tree."""
    archive = src/'src.tar'
    sp.run(['git', 'archive', '-o', archive, CONTROL, 'source', 'include', 'Makefile.native'],
           check=True, cwd=ROOT)
    sp.run(['tar', 'xf', archive, '-C', src], check=True)
    sp.run(['make', '-s', '-C', src, '-f', 'Makefile.native', f'-j{jobs}', 'CXX=g++',
            'PERF=lto', 'all'], check=True)
    return src/'objects-native/lto/RadiSeq'


def sync_pair(work):
    """Sync the two plain mates and their containing directory before any readback."""
    mates = sorted(p for p in work.rglob('*') if p.suffix.lower() in ('.fq', '.fastq'))
    if (len(mates) != 2 or mates[0].parent != mates[1].parent or
            mates[0].stem[:-3] != mates[1].stem[:-3] or mates[0].suffix != mates[1].suffix or
            any(not p.stem.endswith(f'_R{i}') for i, p in enumerate(mates, 1))):
        raise ValueError(f'Expected one plain R1/R2 pair in {work}')
    directory = mates[0].parent
    times = {}
    dfd = os.open(directory, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
    try:
        seen = set()
        for i, path in enumerate(mates, 1):
            fd = os.open(path.name, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK, dir_fd=dfd)
            try:
                info = os.fstat(fd)
                identity = (info.st_dev, info.st_ino)
                if not stat.S_ISREG(info.st_mode) or info.st_size == 0 or identity in seen:
                    raise ValueError(f'Expected distinct nonempty regular files in {work}')
                seen.add(identity)
                start = perf_counter()
                os.fsync(fd)
                times[f'r{i}_sync_s'] = perf_counter() - start
            finally:
                os.close(fd)
        start = perf_counter()
        os.fsync(dfd)
        times['dir_sync_s'] = perf_counter() - start
    finally:
        os.close(dfd)
    return mates, times


def measure(bench, cmd, work, env, timeout):
    # Preserve the suite's wait4 clock. The outer timer also includes its small
    # log open/close and accounting overhead, and locating the two output files.
    log = work.parent/'process.log'
    start = perf_counter()
    stats = bench.measure(cmd, work, env, log, timeout)
    if stats['exit_code']:
        raise RuntimeError(f"Simulator exited with {stats['exit_code']}. See {log}")
    mates, times = sync_pair(work)
    total = perf_counter() - start
    stats.update(times, synced_s=total, added_s=total-stats['wall_s'])
    return mates, stats


def validate(bench, root, work, mates, tool, spec, ref, meta):
    info = bench.validate(root, work, meta['pairs'], tool)
    if (info['pairs'] != meta['pairs'] or info['header_differences'] or
            info['sampled'] <= 0 or info['anchored'] < 0.25*info['sampled'] or
            not 0.9 <= info['inward_fraction'] <= 1):
        raise ValueError(f'Failed paired FASTQ validation in {work.parent}')
    info.update({f'r{i}_sha256': bench.digest(p) for i, p in enumerate(mates, 1)})
    if tool == 'dev':
        src = work/'reads/simulation_manifest.json'
        shutil.copyfile(src, work.parent/src.name)
        m = json.loads(src.read_text())
        expected = dict(status='complete', paired_end=True, read_length=150, compression=False,
                        effective_seed=int(ref['seed']), thread_budget=meta['cpus'],
                        executable_sha256=spec['sha256'], fastq_mode='finish',
                        quality_sampler='indexed', base_call_method='avx512', reverse_complement='avx2')
        if (any(m[k] != v for k, v in expected.items()) or
                m['reference_identity']['reference_sha256'] != meta['reference_sha256']):
            raise ValueError('Unexpected RadiSeq manifest')
        if (info['fastq_bytes'] != int(ref['fastq_bytes']) or
                any(info[k] != ref[k] for k in ('r1_sha256', 'r2_sha256'))):
            raise ValueError('RadiSeq output differs from Phase 12')
    return info


def trial(bench, adapters, root, folder, meta, ref, tool, spec):
    seed = int(ref['seed'])
    cpus = meta['cpus']
    folder.mkdir()
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        work = Path(tmp)
        cmd, env = adapters.command(tool, spec, root, work, cpus, seed, meta['options'])
        if tool == 'dev':
            env.update(ENV)
        cmd = ['taskset', '-c', ','.join(map(str, meta['cpu_order'][:cpus])), *cmd]
        bench.dump(folder/'command.json', dict(argv=cmd, environment=env, cwd=str(work)))
        mates, stats = measure(bench, cmd, work, env, meta['options']['timeout'])
        info = validate(bench, root, work, mates, tool, spec, ref, meta)
        mb = info['pairs'] * 300 / 1e6
        row = dict(tool=tool, repeat=int(ref['repeat']), seed=seed, cpus=cpus,
                   model=adapters.MODELS[tool], mbps=mb/stats['wall_s'],
                   synced_mbps=mb/stats['synced_s'], **stats, **info)
        bench.dump(folder/'result.json', row)
        return row


def summarize(rows):
    groups = {}
    for r in rows:
        group = groups.setdefault(r['seed'], {})
        if r['tool'] not in TOOLS or r['tool'] in group:
            raise ValueError('Unexpected or duplicate tool')
        group[r['tool']] = r
    if not groups or any(len(g) != 2 for g in groups.values()):
        raise ValueError('Incomplete paired comparison')
    print('\nMedians by tool. Rates in Mbp/s, times in seconds.')
    print('tool       exit Mbp/s synced Mbp/s    exit s  synced s   added s      GB')
    summary = []
    for tool in TOOLS:
        s = {key: median(g[tool][key] for g in groups.values()) for key in
             ('mbps', 'synced_mbps', 'wall_s', 'synced_s', 'added_s', 'fastq_bytes')}
        print(f"{tool:9} {s['mbps']:11.2f} {s['synced_mbps']:12.2f} {s['wall_s']:9.4f} "
              f"{s['synced_s']:9.4f} {s['added_s']:9.4f} {s['fastq_bytes']/1e9:7.2f}")
        summary.append(dict(tool=tool, rounds=len(groups), **s))
    for name, key in [('exit', 'wall_s'), ('synced', 'synced_s')]:
        delta = [g['ngsngs'][key]-g['dev'][key] for g in groups.values()]
        print(f'{name:7} RadiSeq seconds saved per seed', *(f'{v:+.4f}' for v in delta),
              f'  wins {sum(v > 0 for v in delta)}/{len(delta)}')
    print('Both tools passed the paired audit. All RadiSeq mate hashes matched Phase 12.')
    print('Screening only. Different models and output sizes. No warmups.')
    return summary


def destination(root, alternate, pairs):
    parent = root.parent if alternate is None else alternate.resolve(strict=True)
    if not parent.is_dir():
        raise ValueError('Choose an existing output directory')
    same = parent.stat().st_dev == root.stat().st_dev
    if alternate is not None and same:
        raise ValueError('Alternate destination is on the Phase 12 filesystem. Check its mount.')
    if alternate is None and not same:
        raise ValueError('Place Phase 12 and 14 on the same filesystem')
    if shutil.disk_usage(parent).free < pairs*850 + 750_000_000:
        raise ValueError('Insufficient free space for one pair of FASTQ files')
    return parent


def run(root, suite, rounds, jobs, alternate=None):
    sys.path.insert(0, str(suite))
    import adapters
    import bench
    adapters.PROFILES['sustained'] = (120, 80)
    meta = json.loads((root/'experiment.json').read_text())
    refs = [group['control'] for group in matched(read(root/'trials.csv'), meta)]
    profile = meta['options']['profile']
    mb, depth = adapters.PROFILES[profile]
    if meta['pairs'] != mb*1_000_000*depth//300:
        raise ValueError('Unexpected pair count for the saved profile')
    cpus = meta['cpu_order'][:meta['cpus']]
    if (len(cpus) < 5 or len(set(cpus)) != meta['cpus'] or
            not set(cpus) <= os.sched_getaffinity(0) or rounds > len(refs)):
        raise ValueError('Need the original CPU allocation and one saved seed per round')
    if bench.digest(root/'synthetic.fa') != meta['reference_sha256']:
        raise ValueError('Phase 12 reference changed')
    cfg = json.loads((suite/'tools.json').read_text())['ngsngs']
    parent = destination(root, alternate, meta['pairs'])
    out = parent/datetime.now().strftime('phase14-%Y%m%d-%H%M%S-%f')
    out.mkdir()
    if out.stat().st_dev != parent.stat().st_dev:
        raise ValueError('Unexpected output filesystem')
    # Keep the saved run immutable even if HTSlib wants to rebuild the FASTA index.
    for name in ('synthetic.fa', 'synthetic.fa.fai', 'fragments.txt'):
        shutil.copyfile(root/name, out/name)
    orders = [TOOLS if i % 2 == 0 else TOOLS[::-1] for i in range(rounds)]
    print(f'{profile}   {len(cpus)} CPUs   paired rounds {rounds}   '
          f'~{meta["pairs"]*1440*rounds/1e9:.1f} GB FASTQ writes. Output {out}', flush=True)
    rows = []
    # The alternate filesystem need not permit executable files.
    with tempfile.TemporaryDirectory(dir=root.parent if alternate else out) as tmp:
        exe = build(Path(tmp), jobs)
        dev = dict(exe=str(exe), version=CONTROL, data=str(ROOT/'radiSeqData'))
        specs = bench.check(dict(dev=dev, ngsngs=cfg), TOOLS)
        if specs['dev']['files'] != meta['builds']['control']['files']:
            raise ValueError('RadiSeq model inputs differ from Phase 12')
        suite_files = ('bench.py', 'adapters.py', 'audit.cpp', 'audit')
        bench.dump(out/'experiment.json', dict(source=str(root), tools=specs, orders=orders,
                   output=str(out), output_device=out.stat().st_dev, source_device=root.stat().st_dev,
                   profile=profile, pairs=meta['pairs'], cpu_order=cpus, filesystem=filesystem(out),
                   reference_sha256=meta['reference_sha256'], memory=meta['options']['memory'],
                   suite={p: bench.digest(suite/p) for p in suite_files}))
        for ref, order in zip(refs, orders):
            for tool in order:
                i = len(rows)+1
                print(f"[{i}/{2*rounds}] {tool} seed {ref['seed']}", flush=True)
                row = trial(bench, adapters, out, out/f'{i:02d}-{tool}', meta, ref, tool, specs[tool])
                print(f"  exit {row['wall_s']:.4f} s   synced {row['synced_s']:.4f} s   "
                      f"added {row['added_s']:.4f} s   R1/R2 fsync "
                      f"{row['r1_sync_s']:.4f}/{row['r2_sync_s']:.4f} s", flush=True)
                rows.append(row)
                save_csv(out/'trials.csv', rows)
    if bench.digest(out/'synthetic.fa') != meta['reference_sha256']:
        raise ValueError('Benchmark reference changed')
    save_csv(out/'summary.csv', summarize(rows))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--p12', type=Path, help='Phase 12 results directory (default latest)')
    parser.add_argument('--suite', type=Path, default=Path.home()/'Downloads/RadiSeq-Bench')
    parser.add_argument('--rounds', type=int, default=2, help='Number of matched seed pairs')
    parser.add_argument('--output-parent', type=Path,
                        help='Existing writable directory on a different mounted filesystem')
    parser.add_argument('--jobs', type=int, default=5)
    args = parser.parse_args()
    if args.jobs < 1 or args.rounds < 1:
        parser.error('Use positive job and round counts')
    if not all((args.suite/f).is_file() for f in ('bench.py', 'adapters.py', 'tools.json', 'audit.cpp')):
        parser.error('Set --suite to an installed RadiSeq-Bench v1.1 directory')
    try:
        run(select(args.p12, 12, 'trials.csv'), args.suite.resolve(), args.rounds, args.jobs, args.output_parent)
    except (KeyError, OSError, RuntimeError, ValueError, sp.CalledProcessError) as exc:
        parser.error(str(exc))
