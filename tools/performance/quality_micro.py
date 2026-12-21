#!/usr/bin/env python3
"""Single-worker timing for the quality draw loop including a checksum."""
import argparse
import csv
import os
from pathlib import Path
import random
import statistics
import subprocess

ROOT = Path(__file__).resolve().parents[2]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('out', type=Path)
    p.add_argument('--repeats', type=int, default=5)
    args = p.parse_args()
    if args.repeats < 1:
        p.error('At least one timed trial required')
    rng = random.Random(83)
    cpu = str(min(os.sched_getaffinity(0)))
    with args.out.open('x', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(['profile','method','repeat','draws','seconds','hash','million_draws_s'])
        for profile in ('HiSeq2500_v150_R1.txt','HiSeq2500_v150_R2.txt'):
            speeds = {'binary':[], 'alias':[], 'avx2':[]}
            hashes = {}
            for rep in range(args.repeats+1):
                order = list(speeds)
                rng.shuffle(order)
                for method in order:
                    line = subprocess.check_output(['taskset','-c',cpu,
                        ROOT/'objects-native/lto/quality_benchmark',ROOT/'radiSeqData'/profile],
                        text=True,env=dict(os.environ,RADISEQ_QUALITY_SAMPLER=method))
                    values = dict(k.split('=') for k in line.strip().split()[1:])
                    group = 'alias' if method=='alias' else 'exact'
                    if hashes.setdefault(group,values['hash'])!=values['hash']:
                        raise ValueError(f'Inconsistent quality hash for {method}')
                    rate = int(values['draws'])/float(values['seconds'])/1e6
                    writer.writerow([profile,method,rep,values['draws'],values['seconds'],values['hash'],rate])
                    if rep:
                        speeds[method].append(rate)
            for method, rates in speeds.items():
                print(profile, method, round(statistics.median(rates),2), 'M draws/s')


if __name__ == '__main__':
    main()
