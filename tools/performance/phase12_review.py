#!/usr/bin/env python3
"""Review existing Phase 11 and 12 CSVs on the benchmark host. No simulation or writes."""
import argparse
import csv
import json
import math
from pathlib import Path
import shutil
from statistics import median
import subprocess

ROOT = Path(__file__).resolve().parents[2] / 'integration-results'
STAGES = ('control', 'fd', 'deep', 'batch')


def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def select(root, phase, filename):
    if root:
        return root.resolve()
    files = sorted(ROOT.glob(f'phase{phase}-*/{filename}'))
    if not files:
        raise ValueError(f'Missing {filename}. Specify --p{phase} DIR')
    return files[-1].parent


def filesystem(path):
    if not shutil.which('findmnt'):
        return 'unknown'
    cmd = ['findmnt', '-n', '-T', str(path), '-o', 'FSTYPE']
    return subprocess.run(cmd, text=True, capture_output=True).stdout.strip() or 'unknown'


def signature(row):
    s = tuple(row[k] for k in ('pairs','fastq_bytes','r1_sha256','r2_sha256'))
    if any(len(h)!=64 for h in s[2:]):
        raise ValueError('Missing mate digest')
    return s


def matched(rows, meta):
    rounds = {}
    for row in rows:
        name, rep = row['stage'], int(row['repeat'])
        group = rounds.setdefault(rep, {})
        if name not in STAGES or name in group or int(row['pairs'])!=meta['pairs']:
            raise ValueError('Unexpected stage, duplicate or incorrect count')
        if int(row['seed']) != int(meta['options']['seed'])+rep:
            raise ValueError('Unexpected seed')
        if not math.isclose(float(row['wall_s'])*float(row['mbps']),
                            meta['pairs']*300/1e6, rel_tol=1e-7):
            raise ValueError('Inconsistent rate and elapsed time')
        group[name]=row
    n=int(meta['options']['repeats'])
    if n<1 or set(rounds)!=set(range(n+1)):
        raise ValueError('Incomplete Phase 12 rounds')
    for rep, group in rounds.items():
        if set(group)!=set(STAGES) or len({signature(r) for r in group.values()})!=1:
            raise ValueError(f'Missing stage or unmatched mates in round {rep}')
    return [rounds[i] for i in range(1,n+1)]


def compare(groups, candidate, base):
    savings, gains = [], []
    for group in groups:
        a,b=(float(group[k]['wall_s']) for k in (base,candidate))
        savings.append(1000*(a-b))
        gains.append(100*(a/b-1))
    return savings, median(gains)


def windows(path, trace):
    rows=read(path)
    end=0.0
    total=0
    for w in rows:
        start,stop=float(w['start_s']),float(w['end_s'])
        if start!=end or not stop>start or int(w['bytes'])<=0:
            raise ValueError('Noncontiguous or empty trace window')
        end=stop
        total+=int(w['bytes'])
    if not rows or total!=int(trace['fastq_bytes']) or end>float(trace['pipeline'])+1e-6:
        raise ValueError('Incomplete trace')
    for key,field in [('write','write_s'),('write_cpu','writer_cpu_s')]:
        if not math.isclose(sum(float(w[field]) for w in rows),float(trace[key]),abs_tol=1e-6):
            raise ValueError('Inconsistent writer clocks')
    return rows


def report_windows(folder, trace):
    rows=windows(folder/'trials'/trace['id']/'windows.csv',trace)
    # Near equal numbers of windows. Compute elapsed-weighted rates including the tail.
    n=min(4,len(rows))
    print(f"\n{trace['depth']}x traced output, {len(rows)} windows")
    print('part    GB through   GB/s   write CPU s   off CPU s   max pair ms   dirty/limit   writeback MiB')
    for i in range(n):
        group=rows[i*len(rows)//n:(i+1)*len(rows)//n]
        duration=float(group[-1]['end_s'])-float(group[0]['start_s'])
        rate=sum(int(r['bytes']) for r in group)/1e9/duration
        cpu=sum(float(r['writer_cpu_s']) for r in group)
        off=max(0,sum(float(r['write_s']) for r in group)-cpu)
        longest=max(float(r['longest_pair_ms']) for r in group)
        ratios=[float(r['dirty_MiB'])/float(r['dirty_threshold_MiB']) for r in group
                if r['dirty_MiB'] and float(r['dirty_threshold_MiB'] or 0)>0]
        writeback=[float(r['writeback_MiB']) for r in group if r['writeback_MiB']]
        dirty=f'{median(ratios):.1%}' if ratios else 'n/a'
        wb=f'{max(writeback):.1f}' if writeback else 'n/a'
        print(f"{i+1}/{n} {float(group[-1]['cumulative_GB']):13.2f} {rate:6.2f} {cpu:13.3f}"
              f" {off:11.3f} {longest:13.1f} {dirty:>13} {wb:>15}")
    print(f"Close {float(trace['close']):.3f} s, commit {float(trace['commit']):.3f} s")


def review(p11,p12):
    meta11,meta12=(json.loads((p/'experiment.json').read_text()) for p in (p11,p12))
    groups=matched(read(p12/'trials.csv'),meta12)
    traces=read(p11/'timing.csv')
    for p in (p11,p12):
        print(p.name,'  current filesystem',filesystem(p))
    print(f"Phase 12 {meta12['options']['profile']}   {len(groups)} timed rounds   mate hashes matched")
    print('candidate vs base    median gain   paired ms saved   wins   individual ms saved')
    for candidate,base in [('fd','control'),('deep','control'),('batch','control'),('batch','fd')]:
        saved, gain=compare(groups,candidate,base)
        print(f"{candidate+' vs '+base:20} {gain:+9.2f}% {median(saved):+17.1f}"
              f"   {sum(s>0 for s in saved)}/{len(saved)}    "+' '.join(f'{s:+.0f}' for s in saved))
    reference=meta11['reference_sha256']==meta12['reference_sha256']
    checked=0
    for depth in meta11['depths']:
        pair=[r for r in traces if int(r['depth'])==depth]
        if len(pair)!=2 or {r['build'] for r in pair}!={'trace','base'} or any(r['status']!='ok' for r in pair):
            raise ValueError(f'Incomplete Phase 11 at {depth}x')
        if signature(pair[0])!=signature(pair[1]):
            raise ValueError('Unmatched Phase 11 mates')
        trace=next(r for r in pair if r['build']=='trace')
        for group in groups:
            r=group['control']
            if reference and (r['pairs'],r['seed'])==(trace['pairs'],trace['seed']):
                if signature(trace)!=signature(r):
                    raise ValueError('Cross-phase FASTQ mismatch. Check settings and model files')
                checked+=1
        report_windows(p11,trace)
    print(f'\nCross-phase mate checks passed for {checked} matching reference, count and seed combinations.')
    print('Dirty ratio is the median host snapshot, writeback is the peak sampled MiB.')
    print('Off CPU includes descheduling. Logical GB/s includes pipeline gaps.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--p11',type=Path)
    p.add_argument('--p12',type=Path)
    args=p.parse_args()
    try:
        review(select(args.p11,11,'timing.csv'),select(args.p12,12,'trials.csv'))
    except (ValueError,KeyError,OSError,ZeroDivisionError) as error:
        p.error(str(error))
