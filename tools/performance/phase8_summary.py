#!/usr/bin/env python3
"""Summarize matched end-to-end and quality-only throughput for phase 8."""
import argparse
import csv
import json
from pathlib import Path
from statistics import median

from stages import PHASE8


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('results', type=Path)
    root = p.parse_args().results
    meta = json.loads((root/'experiment.json').read_text())
    n = meta['options']['repeats']
    if n < 1 or meta['quality_samplers'] != PHASE8:
        raise ValueError('Expected a phase 8 experiment with timed trials')
    trial = {s: {} for s in PHASE8}
    micro = {(s,m): {} for s in PHASE8 for m in (1,2)}
    with (root/'trials.csv').open() as f:
        for row in csv.DictReader(f):
            rep = int(row['repeat'])
            stage = trial[row['stage']]
            if rep in stage or int(row['pairs']) != meta['pairs']:
                raise ValueError('Duplicate trial or wrong pair count')
            stage[rep] = row
    with (root/'micro.csv').open() as f:
        for row in csv.DictReader(f):
            rep = int(row['repeat'])
            group = micro[row['stage'],int(row['mate'])]
            if rep in group or int(row['draws']) != 30000000:
                raise ValueError('Duplicate microbenchmark or wrong draw count')
            group[rep] = row
    for group in [*trial.values(), *micro.values()]:
        if set(group) != set(range(n+1)):
            raise ValueError('Incomplete phase 8 experiment')
    for rep in range(n+1):
        def outputs(row):
            return row['seed'],row['r1_sha256'],row['r2_sha256'],row['fastq_bytes']
        if len({outputs(trial[s][rep]) for s in PHASE8}) != 1:
            raise ValueError(f'FASTQ output mismatch in round {rep}')
        for m in (1,2):
            if len({(micro[s,m][rep]['checksum'], micro[s,m][rep]['next_word']) for s in PHASE8}) != 1:
                raise ValueError(f'Score or stream mismatch for mate {m} round {rep}')
    rounds = range(1,n+1)
    print(f"\n{meta['cpu']}   {meta['cpus']} CPUs   {n} timed rounds   {meta['pairs']:,} pairs")
    print('stage       Mbp/s   wall ms   RSS MiB    R1 M/s    R2 M/s   paired ms saved   wins vs phase7')
    for name, rows in trial.items():
        wall = [float(rows[r]['wall_s'])*1000 for r in rounds]
        delta = [float(trial['phase7'][r]['wall_s'])*1000-t for r,t in zip(rounds,wall)]
        speed = median(float(rows[r]['mbps']) for r in rounds)
        rss = median(float(rows[r]['maxrss_mib']) for r in rounds)
        a,b = [median(float(micro[name,m][r]['million_draws_s']) for r in rounds) for m in (1,2)]
        wins = '-' if name=='phase7' else f'{sum(t>0 for t in delta)}/{n}'
        print(f'{name:8} {speed:8.2f} {median(wall):9.2f} {rss:9.1f} {a:9.2f} {b:9.2f}'
              f' {median(delta):+17.2f}   {wins}')
    print('R1 and R2 are millions of quality draws/s with checksum on one CPU. Warmups excluded.')
    print('Paired savings use the median of same-seed wall differences. Positive values are faster.')
    target = meta['pairs']*300/1e6
    print(f'For this trial size, 800 Mbp/s takes {target/800:.3f} s and 1,000 Mbp/s takes {target/1000:.3f} s.')


if __name__ == '__main__':
    main()
