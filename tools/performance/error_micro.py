#!/usr/bin/env python3
"""Single-core MT19937 and error simulation benchmarks."""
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
    p.add_argument('--repeats', type=int, default=7)
    args = p.parse_args()
    if args.repeats < 1:
        p.error('At least one timed trial required')
    rng = random.Random(83)
    cpu = str(min(os.sched_getaffinity(0)))
    with args.out.open('x', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(['workload','method','repeat','items','seconds','checksum','million_items_s'])
        for workload in ('words','base_calls'):
            speeds = {'scalar':[], 'bulk':[]}
            if workload=='base_calls':
                speeds.update(avx2=[],avx512=[])
            expected = None
            for rep in range(args.repeats+1):
                order = list(speeds)
                rng.shuffle(order)
                for method in order:
                    exe = ROOT/'objects-native/lto/base_call_benchmark'
                    output = subprocess.check_output(['taskset','-c',cpu,exe,method,workload],text=True)
                    items, seconds, checksum = output.strip().split()
                    if expected is None:
                        expected = (items,checksum)
                    if (items,checksum)!=expected:
                        raise ValueError(f'{method} differs on {workload}')
                    rate = int(items)/float(seconds)/1e6
                    writer.writerow([workload,method,rep,items,seconds,checksum,rate])
                    if rep:
                        speeds[method].append(rate)
            for method, rates in speeds.items():
                print(workload, method, round(statistics.median(rates),2), 'M items/s')


if __name__ == '__main__':
    main()
