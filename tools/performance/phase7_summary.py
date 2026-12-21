#!/usr/bin/env python3
"""Report matched wall times, startup medians and throughput targets."""
import argparse
import csv
import json
from pathlib import Path
from statistics import median

from stages import PHASE7


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('out', type=Path)
    root = p.parse_args().out
    meta = json.loads((root/'experiment.json').read_text())
    rounds = meta['options']['repeats']
    size = meta['pairs'] * 300 / 1e6

    def read(filename):
        data = {name: {} for name in PHASE7}
        with (root/filename).open() as f:
            for row in csv.DictReader(f):
                rep = int(row['repeat'])
                block = data[row['stage']]
                if rep in block:
                    raise ValueError(f'Duplicate repeat in {filename}')
                block[rep] = row
        for block in data.values():
            if set(block) != set(range(rounds+1)):
                raise ValueError(f'Incomplete comparison in {filename}')
            del block[0]
        return data

    trials = read('trials.csv')
    startup = read('reference.csv')
    walls = {name: {r: 1000*float(row['wall_s']) for r,row in block.items()}
             for name,block in trials.items()}
    baseline = walls['phase6']
    print(f"\n{meta['cpu']}   {meta['cpus']} CPUs   {rounds} timed rounds   {size:g} Mbp per trial")
    print('stage      Mbp/s    wall ms   saved ms   startup ms   RSS MiB   wins vs phase6')
    for name, block in trials.items():
        speed = median(float(row['mbps']) for row in block.values())
        rss = median(float(row['maxrss_mib']) for row in block.values())
        start = median(float(row['launch_to_validated_ms']) for row in startup[name].values())
        elapsed = median(walls[name].values())
        saved = median(baseline.values()) - elapsed
        wins = sum(walls[name][r] < t for r,t in baseline.items())
        result = '-' if name == 'phase6' else f'{wins}/{rounds}'
        print(f'{name:8} {speed:7.2f} {elapsed:10.2f} {saved:10.2f} {start:12.2f} {rss:9.1f}   {result}')
    print('Startup uses separate short runs. Warmups excluded. All matched FASTQs and identities verified.')
    for target in (800,1000):
        budget = 1000*size/target
        gap = median(walls['template'].values())-budget
        status = f'{gap:.1f} ms more to save' if gap>0 else f'{-gap:.1f} ms to spare'
        print(f'{target:4} Mbp/s requires {budget:.1f} ms or less. Template has {status}.')


if __name__ == '__main__':
    main()
