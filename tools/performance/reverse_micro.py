#!/usr/bin/env python3
"""Single-core medians for the same public function in the phase 3 and 4 builds."""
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
    p.add_argument('--baseline', type=Path, required=True)
    p.add_argument('--repeats', type=int, default=7)
    args = p.parse_args()
    if args.repeats < 1:
        p.error('At least one timed trial required')
    rng = random.Random(83)
    cpu = str(min(os.sched_getaffinity(0)))
    with args.out.open('x', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(['workload','method','repeat','bases','seconds','checksum','mbps'])
        for workload in ('read150','reference'):
            speeds = {'scalar':[], 'avx2':[], 'avx512':[]}
            expected = None
            for rep in range(args.repeats+1):
                order = list(speeds)
                rng.shuffle(order)
                for method in order:
                    exe = args.baseline if method=='scalar' else ROOT/'objects-native/lto/reverse_micro'
                    output = subprocess.check_output(['taskset','-c',cpu,exe.resolve(),workload],
                        text=True,env=dict(os.environ,RADISEQ_REVERSE_COMPLEMENT=method))
                    bases, seconds, checksum = output.strip().split()
                    if expected is None:
                        expected = (bases,checksum)
                    if (bases,checksum)!=expected:
                        raise ValueError(f'{method} differs on {workload}')
                    rate = int(bases)/float(seconds)/1e6
                    writer.writerow([workload,method,rep,bases,seconds,checksum,rate])
                    if rep:
                        speeds[method].append(rate)
            for method, rates in speeds.items():
                print(workload, method, round(statistics.median(rates),2), 'Mbp/s')


if __name__ == '__main__':
    main()
