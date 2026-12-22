#!/usr/bin/env python3
"""Benchmark actual positive-SDD workloads against pre-pool stage 7–8 executable."""

import argparse
from pathlib import Path
import statistics
import tempfile
import shutil
from types import SimpleNamespace
import run as integration
from benchmark_edit_maps import measure, replace_params, output_digest
from test_sdd_compat import damage_fixture


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline', required=True, type=Path)
    p.add_argument('--baseline-data', required=True, type=Path)
    p.add_argument('--candidate', type=Path, default=integration.REPO / 'RadiSeq')
    p.add_argument('--data-dir', type=Path, default=integration.REPO / 'radiSeqData')
    p.add_argument('--out', required=True, type=Path)
    p.add_argument('--scale', type=int, default=10)
    p.add_argument('--coverage', type=float, default=0.02)
    p.add_argument('--cells', type=int, default=4)
    p.add_argument('--repeats', type=int, default=3)
    a = p.parse_args()
    root = a.out.resolve()
    root.mkdir(parents=True, exist_ok=True)
    variants = {
        'baseline': (a.baseline.resolve(), a.baseline_data.resolve(), {}),
        'edit_map': (a.candidate.resolve(), a.data_dir.resolve(), {'sdd_edit_maps': 'true'}),
        'fasta_compat': (a.candidate.resolve(), a.data_dir.resolve(), {'sdd_edit_maps': 'false'}),
        'budget4': (a.candidate.resolve(), a.data_dir.resolve(), {'total_thread_budget': 4}),
        'budget8': (a.candidate.resolve(), a.data_dir.resolve(), {'total_thread_budget': 8}),
    }
    integration.LENGTHS = {k: v * a.scale for k, v in integration.LENGTHS.items()}
    conf = SimpleNamespace(
        threads=4,
        cells=a.cells,
        seed=424242,
        coverage=a.coverage,
        indel_frequency=0,
        sv_frequency=0,
    )
    result = {
        'method': 'full simulator process; Linux wait4 peak RSS and CPU seconds, 15 ms sampled scratch disk and native threads; interleaved runs',
        'baseline_sha256': integration.sha(a.baseline),
        'candidate_sha256': integration.sha(a.candidate),
        'workload': {
            'haploid_reference_bases': sum(integration.LENGTHS.values()),
            'cells': a.cells,
            'coverage_per_cell': a.coverage,
            'repeats': a.repeats,
            'damage': 'two base lesions per cell (the baseline has strand-break correctness bugs, so use base-only for exact comparable performance)',
        },
        'benchmark': {},
    }
    with tempfile.TemporaryDirectory(prefix='radiseq-sdd-bench-', dir=root) as tmp:
        work = Path(tmp)
        integration.reference(work, 424242)
        path = work / 'zero_damage.sdd'
        path.write_text(damage_fixture(path.read_text(), a.cells))
        runs = {key: [] for key in variants}
        expected = None
        for trial in range(a.repeats):
            keys = list(variants)
            shift = trial % len(keys)
            for key in keys[shift:] + keys[:shift]:
                exe, data, settings = variants[key]
                dest = work / f'{key}_{trial + 1}'
                dest.mkdir()
                integration.params(work, dest, conf, True)
                if settings:
                    replace_params(dest, settings)
                metrics = measure(exe, data, dest)
                log = (dest / 'run.log').read_text()
                assert f'Built damage genomes of {a.cells} cells' in log
                hashes = output_digest(dest)
                if expected is None:
                    expected = hashes
                else:
                    assert hashes == expected, f'Output mismatch: {key}'
                if key.startswith('budget'):
                    assert metrics['sampled_peak_native_threads'] <= int(key[6:])
                runs[key].append(metrics)
                shutil.copy2(dest / 'run.log', root / f'{dest.name}.log')
                shutil.rmtree(dest)
                print(key, trial + 1, metrics, flush=True)
        for key, rows in runs.items():
            result['benchmark'][key] = {
                'runs': rows,
                'median': {k: statistics.median(r[k] for r in rows) for k in rows[0]},
            }
    result['identical_metadata_truth_fastq_hashes'] = True
    integration.dump(root / 'sdd_benchmark.json', result)


if __name__ == '__main__':
    main()
