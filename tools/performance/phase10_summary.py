#!/usr/bin/env python3
"""Check phase 10 results and compare PGO within each quality method."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from statistics import median

from stages import PHASE10


def read_trials(root, meta):
    n = meta['options']['repeats']
    if n < 1 or meta['quality_samplers'] != PHASE10:
        raise ValueError('Expected phase 10 results with timed trials')
    training = meta['training']
    if training['reference_sha256'] == meta['reference_sha256']:
        raise ValueError('Training reference repeated')
    if training['fastq_sha256']['indexed'] != training['fastq_sha256']['simd512']:
        raise ValueError('Training output mismatch')
    trials = {name: {} for name in PHASE10}
    schedule = []
    with (root/'trials.csv').open() as f:
        for row in csv.DictReader(f):
            stage = row['stage']
            rep = int(row['repeat'])
            if rep in trials[stage] or int(row['pairs']) != meta['pairs']:
                raise ValueError('Duplicate trial or incorrect pair count')
            if int(row['seed']) == training['seed']:
                raise ValueError('Training seed repeated')
            schedule.append([stage,rep])
            trials[stage][rep] = row
    if schedule != meta['schedule'] or any(set(rows) != set(range(n+1)) for rows in trials.values()):
        raise ValueError('Incomplete or reordered experiment')
    for rep in range(n+1):
        rows = [group[rep] for group in trials.values()]
        for key in ('seed','r1_sha256','r2_sha256','fastq_bytes'):
            if len({row[key] for row in rows}) != 1:
                raise ValueError(f'{key} mismatch in round {rep}')
    return trials


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('results',type=Path)
    root = parser.parse_args().results
    meta = json.loads((root/'experiment.json').read_text())
    trials = read_trials(root,meta)
    for stage, label in [('phase9','lto'),('pgo','pgo')]:
        if (root/'bin').exists():
            binary = root/'bin'/f'RadiSeq-{label}'
            if hashlib.sha256(binary.read_bytes()).hexdigest() != meta['builds'][stage]['sha256']:
                raise ValueError(f'{label} binary differs from benchmark')
    n = meta['options']['repeats']
    rounds = range(1,n+1)
    print(f"\n{meta['cpu']}   {meta['cpus']} CPUs   {n} timed rounds   {meta['pairs']:,} pairs")
    print('stage    quality      Mbp/s   wall ms   CPU s   RSS MiB     GB/s    vs phase9')
    rates = {}
    for name, rows in trials.items():
        def middle(key):
            return median(float(rows[r][key]) for r in rounds)
        gb = median(int(rows[r]['fastq_bytes'])/float(rows[r]['wall_s'])/1e9 for r in rounds)
        rates[name] = middle('mbps')
        print(f"{name:8} {PHASE10[name]:8} {rates[name]:9.2f} {middle('wall_s')*1000:9.2f}"
              f" {middle('cpu_s'):7.3f} {middle('maxrss_mib'):9.1f} {gb:8.2f}"
              f" {100*(rates[name]/rates['phase9']-1):+10.2f}%")
    for candidate,baseline in [('pgo','phase9'),('pgo512','lto512'),('pgo512','pgo'),('pgo512','phase9')]:
        saved = [1000*(float(trials[baseline][r]['wall_s'])-float(trials[candidate][r]['wall_s']))
                 for r in rounds]
        print(f'{candidate:7} vs {baseline:7}  {100*(rates[candidate]/rates[baseline]-1):+6.2f}%'
              f'  paired savings {median(saved):+8.2f} ms   wins {sum(t>0 for t in saved)}/{n}')
    best = max(rates,key=rates.get)
    target = meta['pairs']*300/1e6
    gap = median(1000*float(trials[best][r]['wall_s']) for r in rounds)-target
    print('Warmups and training excluded. Positive paired savings mean faster completion.')
    print(f'1,000 Mbp/s requires {target:.2f} ms. {best} has {abs(gap):.2f} ms '
          + ('left to save.' if gap>0 else 'to spare.'))


if __name__=='__main__':
    main()
