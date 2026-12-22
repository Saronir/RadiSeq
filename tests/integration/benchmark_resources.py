#!/usr/bin/env python3
"""Compare two RadiSeq builds using identical mutation JSON and a larger synthetic genome.
Linux GNU time; sequential runs, no bioinformatics dependencies. Reports whole-process peak RSS.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
from types import SimpleNamespace
import run as integration


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline', type=Path, required=True, help='Pre-hardening RadiSeq executable')
    p.add_argument('--candidate', type=Path, default=integration.REPO / 'RadiSeq')
    p.add_argument('--baseline-data', type=Path, required=True)
    p.add_argument('--candidate-data', type=Path, default=integration.REPO / 'radiSeqData')
    p.add_argument('--out', type=Path, required=True, help='New output directory')
    p.add_argument(
        '--scale', type=int, default=10, help='Multiplier for integration reference lengths'
    )
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--coverage', type=float, default=0.05)
    p.add_argument('--repeats', type=int, default=1)
    a = p.parse_args()
    assert a.scale >= 1 and a.threads >= 1 and a.coverage > 0 and a.repeats >= 1
    work = a.out.resolve()
    work.mkdir(parents=True, exist_ok=False)
    for k in integration.LENGTHS:
        integration.LENGTHS[k] *= a.scale
    integration.reference(work, 424242)
    conf = SimpleNamespace(
        threads=a.threads,
        cells=1,
        seed=424242,
        coverage=a.coverage,
        indel_frequency=30,
        sv_frequency=25,
    )
    evaluator = integration.load_evaluator()

    def run_one(name, exe, data, replay=None):
        d = work / name
        d.mkdir()
        integration.params(work, d, conf, False)
        par = d / 'parameters.txt'
        # Keep frequencies positive for backwards-compatible JSON activation.
        if replay is not None:
            par.write_text(
                re.sub(
                    r'^input_mutations_path\s*=.*$',
                    lambda _: f'input_mutations_path = {replay}',
                    par.read_text(),
                    flags=re.M,
                )
            )
        env = {**os.environ, 'RADISEQ_DATA_DIR': str(data.resolve())}
        timefile = d / 'time.tsv'
        log = d / 'radiseq.log'
        with log.open('w') as f:
            proc = subprocess.run(
                [
                    '/usr/bin/time',
                    '-f',
                    '%e\t%M',
                    '-o',
                    str(timefile),
                    str(exe.resolve()),
                    'parameters.txt',
                ],
                cwd=d,
                env=env,
                stdout=f,
                stderr=subprocess.STDOUT,
            )
        if proc.returncode:
            raise RuntimeError(f'{name} failed: {log}')
        elapsed, rss = timefile.read_text().strip().split('\t')
        fq = d / 'fastq'
        md = fq / 'Mutated_cell_1_mutations.json'
        # Ignore non-semantic JSON formatting and the truth report's pointer-bearing header.
        rows = evaluator.load_truth(fq / 'mutations.txt')
        row_hash = hashlib.sha256(json.dumps(rows, sort_keys=True).encode()).hexdigest()
        return md, {
            'name': name,
            'wall_seconds': float(elapsed),
            'peak_rss_kib': int(rss),
            'truth_rows_sha256': row_hash,
            'metadata_sha256': integration.sha(md),
            'fastq_sha256': [integration.sha(x) for x in sorted(fq.glob('*.fastq.gz'))],
        }

    replay, _ = run_one('prepare', a.candidate, a.candidate_data)
    results = []
    for i in range(a.repeats):
        # Alternate order to reduce cache/order bias.
        builds = [
            ('baseline', a.baseline, a.baseline_data),
            ('candidate', a.candidate, a.candidate_data),
        ]
        if i % 2:
            builds.reverse()
        for name, exe, data in builds:
            _, row = run_one(f'{name}-{i + 1}', exe, data, replay)
            results.append(row)
            print(row, flush=True)
    same = all(
        (r['truth_rows_sha256'], r['fastq_sha256'])
        == (results[0]['truth_rows_sha256'], results[0]['fastq_sha256'])
        for r in results
    )
    report = {
        'reference_bp': sum(integration.LENGTHS.values()),
        'threads': a.threads,
        'coverage': a.coverage,
        'scale': a.scale,
        'baseline_executable_sha256': integration.sha(a.baseline.resolve()),
        'candidate_executable_sha256': integration.sha(a.candidate.resolve()),
        'truth_and_fastqs_identical': same,
        'runs': results,
    }
    integration.dump(work / 'benchmark.json', report)
    if not same:
        raise RuntimeError(
            'Baseline and candidate output differs; inspect the report before interpreting timings.'
        )


if __name__ == '__main__':
    main()
