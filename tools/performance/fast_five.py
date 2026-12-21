#!/usr/bin/env python3
"""Run RadiSeq-Bench with only the five retained tools and a fresh dev binary."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]
TOOLS = ('dev', 'original', 'modern', 'randomreadsmg', 'ngsngs')


def sustained_suite(suite, dest):
    """Extend a private copy of the v1.1 adapters. Keep the installed suite intact."""
    dest.mkdir()
    for name in ('run.sh', 'bench.py', 'report.py', 'adapters.py', 'audit.cpp'):
        shutil.copyfile(suite/name, dest/name)
    (dest/'.bench').symlink_to(suite/'.bench', target_is_directory=True)
    # Both the scheduler and the simulator commands import the same PROFILES.
    # This also puts the depth in experiment.json and hashes the adjusted adapter.
    with (dest/'adapters.py').open('a') as f:
        f.write("\nPROFILES['sustained'] = (120, 80)\n")
    return dest


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--suite', type=Path, default=Path.home()/'Downloads/RadiSeq-Bench')
    p.add_argument('--variant', choices=('native','portable','lto'), default='lto')
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--cpus', default='16')
    p.add_argument('--profile', choices=('smoke','quick','standard','sustained','large'),
                   default='standard', help='standard is 120 Mb at 20x, sustained is 120 Mb at 80x')
    p.add_argument('--repeats', type=int, default=3)
    p.add_argument('--memory', type=int, default=96)
    p.add_argument('--jobs', type=int, default=6)
    p.add_argument('--head-to-head', action='store_true',
                   help='Run only the fresh RadiSeq build and NGSNGS')
    a = p.parse_args()
    tools = ('dev','ngsngs') if a.head_to_head else TOOLS
    # With one CPU ceiling and one warmup, seed 84 alternates the
    # first simulator over six measured rounds in the v1.1 scheduler.
    order = ['--order-seed','84'] if a.head_to_head else []
    # With one CPU limit, each of the five tools occupies each timed position once.
    if not a.head_to_head and a.repeats == 5 and ',' not in a.cpus:
        order = ['--order-seed','60278']
    suite = a.suite.resolve()
    out = a.out.resolve()
    if out.exists() or a.jobs < 1 or a.repeats < 1:
        p.error('Use a fresh output path and positive jobs and repeats')
    specs = json.loads((suite/'tools.json').read_text())
    cfg = {name: specs[name] for name in tools if name != 'dev'}
    subprocess.run(['make','-B','-f','Makefile.native','-j',str(a.jobs),
                    'CXX=g++','PERF='+a.variant,'all'], cwd=ROOT, check=True)
    revision = subprocess.check_output(['git','rev-parse','HEAD'], cwd=ROOT, text=True).strip()
    if subprocess.check_output(['git','status','--porcelain','--','source','include',
                                'Makefile.native','radiSeqData'], cwd=ROOT):
        revision += '-local'
    cfg['dev'] = dict(exe=str(ROOT/'objects-native'/a.variant/'RadiSeq'),
                      version=revision+'-'+a.variant, data=str(ROOT/'radiSeqData'))
    # The temporary v1.1 FASTQ validator needs an executable filesystem.
    with tempfile.TemporaryDirectory(dir=ROOT/'objects-native' if a.profile == 'sustained' else None) as tmp:
        config = Path(tmp)/'tools.json'
        config.write_text(json.dumps(cfg, indent=2))
        for f in ('packages.txt', 'packages-bbmap.txt'):
            if (suite/f).exists():
                shutil.copyfile(suite/f, config.parent/f)
        if a.profile == 'sustained':
            suite = sustained_suite(suite, Path(tmp)/'suite')
        subprocess.run(['bash', 'run.sh', '--config', str(config), '--tools', ','.join(tools), *order,
                        '--profile', a.profile, '--cpus', a.cpus, '--warmups', '1',
                        '--repeats', str(a.repeats), '--memory', str(a.memory),
                        '--out', str(out)], cwd=suite, check=True)


if __name__ == '__main__':
    main()
