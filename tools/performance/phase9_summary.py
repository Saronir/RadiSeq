#!/usr/bin/env python3
"""Report FASTQ throughput with matched wall differences and actual byte counts."""
import argparse
import csv
import json
from pathlib import Path
from statistics import median

from stages import PHASE9, PHASE12


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('results', type=Path)
    root = p.parse_args().results
    meta = json.loads((root/'experiment.json').read_text())
    n = meta['options']['repeats']
    stages=PHASE12 if meta['quality_samplers']==PHASE12 else PHASE9
    baseline=next(iter(stages))
    if n < 1 or meta['quality_samplers'] != stages:
        raise ValueError('Expected a phase 9 or 12 experiment with timed trials')
    trials = {name: {} for name in stages}
    with (root/'trials.csv').open() as f:
        for row in csv.DictReader(f):
            group = trials[row['stage']]
            rep = int(row['repeat'])
            if rep in group or int(row['pairs']) != meta['pairs']:
                raise ValueError('Duplicate trial or incorrect pair count')
            group[rep] = row
    if any(set(group) != set(range(n+1)) for group in trials.values()):
        raise ValueError('Incomplete writer experiment')
    for rep in range(n+1):
        rows = [group[rep] for group in trials.values()]
        for key in ('seed','r1_sha256','r2_sha256','fastq_bytes'):
            if len({row[key] for row in rows}) != 1:
                raise ValueError(f'{key} mismatch in round {rep}')
    print(f"\n{meta['cpu']}   {meta['cpus']} CPUs   {n} timed rounds   {meta['pairs']:,} pairs")
    print(f'stage       Mbp/s    wall ms    CPU s   RSS MiB   GB/s   paired ms saved   wins vs {baseline}')
    rounds = range(1,n+1)
    size = meta['pairs']*300/1e6
    for name, rows in trials.items():
        def middle(key):
            return median(float(rows[r][key]) for r in rounds)
        delta = [1000*(float(trials[baseline][r]['wall_s'])-float(rows[r]['wall_s'])) for r in rounds]
        gb = median(int(rows[r]['fastq_bytes'])/float(rows[r]['wall_s'])/1e9 for r in rounds)
        wins = '-' if name==baseline else f'{sum(t>0 for t in delta)}/{n}'
        print(f"{name:8} {middle('mbps'):8.2f} {middle('wall_s')*1000:10.2f}"
              f" {middle('cpu_s'):8.3f} {middle('maxrss_mib'):9.1f} {gb:6.2f}"
              f" {median(delta):+17.2f}   {wins}")
    if stages == PHASE12:
        paired = [1000*(float(trials['fd'][r]['wall_s'])-float(trials['batch'][r]['wall_s']))
                  for r in rounds]
        print(f"Grouping alone, batch vs fd: {median(paired):+.2f} ms saved, "
              f"{sum(t>0 for t in paired)}/{n} wins")
    print('GB/s uses actual FASTQ bytes divided by end-to-end time. Warmups excluded.')
    print('Paired savings use the median same-seed wall difference. Positive values are faster.')
    print(f'For these trials 800 Mbp/s takes {size/800:.3f} s and 1,000 Mbp/s takes {size/1000:.3f} s.')


if __name__ == '__main__':
    main()
