#!/usr/bin/env python3
"""Compare two reports from the same workload; never treat missing runs as zero."""

import argparse
import json
from pathlib import Path
import statistics
from diagnostics import tsv, require

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('baseline', type=Path)
p.add_argument('candidate', type=Path)
p.add_argument('--out', type=Path, required=True)
a = p.parse_args()
old, new = [json.loads(f.read_text()) for f in (a.baseline, a.candidate)]
require(
    old['status'].endswith('_PASS') and new['status'].endswith('_PASS'),
    'Both reports must have completed successfully',
)
require(old['reference_sha256'] == new['reference_sha256'], 'Different reference')
for k in (
    'seed',
    'cells',
    'coverage',
    'low_coverage',
    'dsbs',
    'scale',
    'sv_frequency',
    'indel_frequency',
):
    require(old['config'].get(k) == new['config'].get(k), f'Different workload parameter: {k}')
keys = lambda r: {(x['mode'], x['threads']) for x in r['performance']}
rows = []
for mode, threads in sorted(keys(old) & keys(new)):
    b, c = [
        [x for x in r['performance'] if (x['mode'], x['threads']) == (mode, threads)]
        for r in (old, new)
    ]

    def med(values, key):
        return statistics.median(x[key] for x in values)

    bw, cw = med(b, 'wall_seconds'), med(c, 'wall_seconds')
    br, cr = med(b, 'gnu_time_max_rss_kib'), med(c, 'gnu_time_max_rss_kib')
    bc, cc = med(b, 'reads'), med(c, 'reads')
    same = old['datasets'][mode].get('output_sha256') == new['datasets'][mode].get(
        'output_sha256'
    ) and bool(old['datasets'][mode].get('output_sha256'))
    rows.append(
        dict(
            mode=mode,
            threads=threads,
            baseline_repeats=len(b),
            candidate_repeats=len(c),
            baseline_wall_s=bw,
            candidate_wall_s=cw,
            wall_speedup=bw / cw,
            baseline_rss_mib=br / 1024,
            candidate_rss_mib=cr / 1024,
            rss_reduction_percent=100 * (1 - cr / br) if br else None,
            baseline_reads=bc,
            candidate_reads=cc,
            identical_biological_output_digests=same,
            throughput_speedup=(cc / cw) / (bc / bw) if bc else None,
        )
    )
require(rows, 'No matched cases')
require(not a.out.exists(), 'Comparison output already exists')
tsv(a.out, rows)
print('Comparison:', a.out)
print(
    'Different digests are not necessarily incorrect, but invalidate strict like-for-like output equivalence. Compare on the same host and compiler flags.'
)
