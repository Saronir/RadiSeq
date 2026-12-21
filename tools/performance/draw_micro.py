#!/usr/bin/env python3
"""Compare seeded bulk-worker CDF sampling across pinned builds."""
import argparse
import csv
import os
from pathlib import Path
import random
from statistics import median
import subprocess
from stages import PHASE6, PHASE8, ROOT


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('out', type=Path)
    p.add_argument('--bins', type=Path, default=ROOT/'objects-native/p6')
    p.add_argument('--repeats', type=int, default=5)
    p.add_argument('--phase8', action='store_true')
    args = p.parse_args()
    methods = PHASE8 if args.phase8 else PHASE6
    if args.repeats < 1:
        p.error('Need at least one timed repeat')
    cpu = str(min(os.sched_getaffinity(0)))
    rng = random.Random(83)
    with args.out.open('x', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(('mate','stage','repeat','draws','seconds','checksum','next_word','million_draws_s'))
        for mate in (1,2):
            profile = ROOT/'radiSeqData'/f'HiSeq2500_v150_R{mate}.txt'
            speeds = {s:[] for s in methods if s!='load'}
            expected = None
            for rep in range(args.repeats+1):
                order = list(speeds)
                rng.shuffle(order)
                for stage in order:
                    exe = args.bins/stage/'quality_draw_benchmark'
                    env = dict(os.environ, RADISEQ_QUALITY_SAMPLER=methods[stage])
                    result = subprocess.check_output(['taskset','-c',cpu,exe,profile],env=env,text=True)
                    draws, seconds, checksum, word = result.split()
                    if expected is None:
                        expected = (draws,checksum,word)
                    if int(draws)!=30000000 or (draws,checksum,word)!=expected:
                        raise ValueError(f'R{mate} {stage} changed scores or RNG state')
                    rate = int(draws)/float(seconds)/1e6
                    w.writerow((mate,stage,rep,draws,seconds,checksum,word,rate))
                    if rep:
                        speeds[stage].append(rate)
            for stage, rates in speeds.items():
                print(f'R{mate} {stage:8s} {median(rates):.2f} million quality draws/s')


if __name__=='__main__':
    main()
