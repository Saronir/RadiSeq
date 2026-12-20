#!/usr/bin/env python3
"""Reproducible Linux benchmark. Binaries must be built with identical flags.
Peak RSS is per executed child (wait4), not the Python parent. JSON includes
every repetition and actual read counts. Single-mode gzip hashes must match.
"""
import argparse
import hashlib
import json
import os
import platform
from pathlib import Path
import random
import re
import shutil
import statistics
import subprocess
import tempfile
import time

def run(cmd, log):
    with log.open('w') as handle:
        start=time.perf_counter()
        p=subprocess.Popen([str(x) for x in cmd],stdout=handle,stderr=subprocess.STDOUT)
        _,status,usage=os.wait4(p.pid,0)
        wall=time.perf_counter()-start
        p.returncode=os.waitstatus_to_exitcode(status)
    text=log.read_text()
    if p.returncode: raise RuntimeError(f'{cmd}: {text[-3000:]}')
    return {'wall_seconds':wall,'peak_rss_kib':usage.ru_maxrss},text

def fixture(path,lengths):
    rng=random.Random(2026)
    with path.open('wb') as f:
        for i,length in enumerate(lengths):
            f.write(f'>chr{i+1}\n'.encode())
            block=''.join(rng.choices('ACGT',k=min(length,2**20))).encode()
            blocks,extra=divmod(length,len(block))
            for _ in range(blocks): f.write(block)
            f.write(block[:extra]+b'\n')

def sha(path):
    with path.open('rb') as f:
        h=hashlib.sha256()
        for b in iter(lambda:f.read(2**20),b''): h.update(b)
        return h.hexdigest()

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--baseline',required=True,type=Path)
    ap.add_argument('--candidate',required=True,type=Path)
    ap.add_argument('--allocator',required=True,type=Path)
    ap.add_argument('--profile',required=True,type=Path)
    ap.add_argument('--out',required=True,type=Path)
    ap.add_argument('--repeats',type=int,default=3)
    ap.add_argument('--threads',type=int,default=1)
    ap.add_argument('--memory-scale-mib',type=int,default=24)
    a=ap.parse_args()
    assert a.repeats>0 and a.threads>0 and a.memory_scale_mib>=2
    for k in ('baseline','candidate','allocator','profile','out'): setattr(a,k,getattr(a,k).resolve())
    a.out.mkdir(parents=True,exist_ok=False)
    report={'schema_version':1,'repeats':a.repeats,'threads':a.threads,
            'memory_scale_mib':a.memory_scale_mib,'platform':platform.platform(),
            'logical_cpus':os.cpu_count(),'binary_sha256':{k:sha(getattr(a,k)) for k in ('baseline','candidate','allocator')},
            'allocation':[],'pipeline':[]}
    def checkpoint():
        (a.out/'benchmark.json').write_text(json.dumps(report,indent=2)+'\n')
    for fragments in (10_000_000,100_000_000):
        for r in range(a.repeats):
            for mode in (('legacy','multinomial') if r%2==0 else ('multinomial','legacy')):
                result,text=run([a.allocator,mode,fragments,100,92],a.out/f'alloc-{fragments}-{r}-{mode}.log')
                result.update(mode=mode,fragments=fragments,repeat=r+1,
                              allocation_seconds=float(re.search(r'allocation_seconds=([\d.e+-]+)',text)[1]),
                              nonzero_records=int(re.search(r'nonzero_records=(\d+)',text)[1]))
                assert int(re.search(r'fragments=(\d+)',text)[1])==fragments
                report['allocation'].append(result)
                print(result,flush=True)
                checkpoint()
    with tempfile.TemporaryDirectory(prefix='fixtures-',dir=a.out) as temp:
        root=Path(temp)
        for workload in ('single_mda_memory','bulk_pipeline'):
            if workload=='single_mda_memory':
                # 8 uneven chromosomes, MDA/GC, one cell. Budget holds one
                # largest context but not two typical contexts.
                unit=a.memory_scale_mib*2**20
                lengths=[unit,unit*4//3,unit*2//3,unit,unit*4//3,unit*2//3,unit,unit]
                budget=(unit*4//3)//2**20+5
                coverage,cells,mode='0.5',1,'single'
                variants=[('baseline',a.baseline,0),('candidate_unlimited',a.candidate,0),('candidate_capped',a.candidate,budget)]
            else:
                lengths=[524288]*8
                coverage,cells,mode='12',4,'bulk'
                variants=[('baseline',a.baseline,0),('candidate',a.candidate,0)]
            source=root/f'{workload}.fa'; fixture(source,lengths)
            reference_hashes=None; reference_reads=None
            for r in range(a.repeats):
                # Rotate order to reduce systematic timing bias.
                order=variants[r%len(variants):]+variants[:r%len(variants)]
                for kind,binary,cap in order:
                    dest=root/f'{workload}-{kind}-{r}'; (dest/'temp').mkdir(parents=True)
                    (dest/'temp'/'fixture.fa').symlink_to(source)
                    result,text=run([binary,dest,mode,a.threads,cap,coverage,a.profile,','.join(map(str,lengths)),cells],
                                    a.out/f'{workload}-{kind}-{r}.log')
                    hashes={p.name:sha(p) for p in sorted(dest.glob('*.fastq.gz'))}
                    reads=int(re.search(r'BENCH_READS=(\d+)',text)[1])
                    if reference_reads is None: reference_reads=reads
                    assert reads==reference_reads and reads>0
                    if mode=='single':
                        if reference_hashes is None: reference_hashes=hashes
                        assert reference_hashes==hashes,'Memory budget changed FASTQ bytes'
                    mem=[int(x) for x in re.findall(r'peak_charged_bytes=(\d+)',text)]
                    contexts=[int(x) for x in re.findall(r'peak_contexts=(\d+)',text)]
                    waits=[int(x) for x in re.findall(r'waits=(\d+)',text)]
                    if cap: assert mem and max(mem)<=cap*2**20 and all(x==0 for x in map(int,re.findall(r'live_bytes=(\d+)',text)))
                    result.update(workload=workload,variant=kind,repeat=r+1,reads=reads,budget_mib=cap,
                                  fixture_bases=sum(lengths),cells=cells,coverage=float(coverage),
                                  sequence_seconds=float(re.search(r'sequence_seconds=([\d.e+-]+)',text)[1]),
                                  peak_charged_bytes=max(mem) if mem else None,
                                  peak_contexts=max(contexts) if contexts else None,
                                  budget_waits=sum(waits) if waits else None,fastq_sha256=hashes)
                    report['pipeline'].append(result); print(result,flush=True)
                    checkpoint(); shutil.rmtree(dest)
    for key,fields,group in [('allocation',['allocation_seconds','peak_rss_kib'],('fragments','mode')),
                             ('pipeline',['wall_seconds','peak_rss_kib','sequence_seconds'],('workload','variant'))]:
        groups={}
        for row in report[key]:groups.setdefault(tuple(row[f] for f in group),[]).append(row)
        report[key+'_medians']=[{**dict(zip(group,k)),**{f:statistics.median(x[f] for x in rows) for f in fields}}
                                for k,rows in groups.items()]
    checkpoint()
if __name__=='__main__': main()
