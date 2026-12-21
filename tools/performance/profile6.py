#!/usr/bin/env python3
"""Untimed Linux x86-64 SIGPROF samples for the two pinned endpoints."""
import argparse
import bisect
from collections import Counter
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from stages import ROOT, phase6_env, check_phase6


def summarize(exe, samples):
    nm = subprocess.check_output(['nm','-n','-C',exe],text=True)
    symbols = {int(s[0],16):s[2] for line in nm.splitlines()
               if len(s:=line.split(None,2))==3 and s[1] in ('t','T','w','W')}
    # dladdr supplies offsets relative to the mapped image. For non-PIE
    # executables nm uses virtual addresses relative to the first LOAD.
    image_base = 0
    if exe.read_bytes()[16:18]==b'\x02\x00':
        headers = subprocess.check_output(['readelf','-lW',exe],text=True,env=dict(os.environ,LC_ALL='C'))
        image_base = next(int(row.split()[2],16) for row in headers.splitlines() if row.strip().startswith('LOAD '))
    keys = sorted(symbols)
    counts = Counter()
    for line in samples.read_text().splitlines():
        addr, module, name = line.split('\t')
        if Path(module).name==exe.name:
            i = bisect.bisect_right(keys,int(addr,16)+image_base)-1
            name = symbols[keys[i]] if i>=0 else '?'
        counts[Path(module).name,name]+=1
    if not counts:
        raise RuntimeError('No SIGPROF samples')
    return counts


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--suite',type=Path,required=True)
    p.add_argument('--bins',type=Path,required=True)
    args = p.parse_args()
    root = args.out.resolve()
    meta = json.loads((root/'experiment.json').read_text())
    sys.path.insert(0,str(args.suite.resolve()))
    import bench
    import adapters
    with (root/'trials.csv').open() as f:
        warm = next(row for row in csv.DictReader(f) if row['repeat']=='0')
    with tempfile.TemporaryDirectory(dir=root) as tmp, (root/'profile.csv').open('x',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(('stage','cpus','module','symbol','samples','total','in_executable'))
        lib = Path(tmp)/'sample.so'
        subprocess.run(['gcc','-O2','-fPIC','-shared',Path(__file__).with_name('sample_pc.c'),
                        '-ldl','-o',lib],check=True)
        n = meta['cpus']
        for stage in ('phase5','tickets'):
            exe = (args.bins/stage/'RadiSeq').resolve()
            if bench.digest(exe)!=meta['builds'][stage]['sha256']:
                raise RuntimeError('Profile binary differs from timed build')
            with tempfile.TemporaryDirectory(dir=tmp) as run:
                work = Path(run)/'payload'
                work.mkdir()
                cmd,env = adapters.command('dev',dict(exe=exe,data=str(ROOT/'radiSeqData')),
                                           root,work,n,int(warm['seed']),meta['options'])
                phase6_env(env,stage)
                pc = Path(run)/'pc.tsv'
                cpus = ','.join(map(str,meta['cpu_order'][:n]))
                # Restrict the profiling library to the simulator process.
                with (root/f'profile-{stage}.log').open('w') as log:
                    subprocess.run(['taskset','-c',cpus,'env',f'LD_PRELOAD={lib}',*cmd],
                                   cwd=work,env=dict(os.environ,**env,RADISEQ_PC_FILE=str(pc)),
                                   stdout=log,stderr=subprocess.STDOUT,check=True,timeout=3600)
                manifest = json.loads((work/'reads/simulation_manifest.json').read_text())
                check_phase6(manifest,stage)
                hashes = [bench.digest(x) for x in sorted(work.rglob('*.fastq'))]
                if hashes!=[warm['r1_sha256'],warm['r2_sha256']]:
                    raise RuntimeError('Profile output mismatch')
                counts = summarize(exe,pc)
                total = sum(counts.values())
                local = sum(v for (mod,_),v in counts.items() if mod==exe.name)
                if not local:
                    raise RuntimeError('No executable samples')
                for (mod,name),v in counts.most_common():
                    writer.writerow((stage,n,mod,name,v,total,local))
                print(stage,local,'samples in RadiSeq,',total,'total. FASTQ hashes matched.')


if __name__=='__main__':
    main()
