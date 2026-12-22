#!/usr/bin/env python3
"""Compare actual RadiSeq processes, legacy baseline vs edit maps/FASTA mode.
Linux /proc sampling, wait4 peak RSS; no external alignment tools required.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import tempfile
import time
from types import SimpleNamespace
import run as integration


def replace_params(dest, changes):
    path = dest / 'parameters.txt'
    text = path.read_text()
    for key, value in changes.items():
        text, n = re.subn(
            r'^\s*' + re.escape(key) + r'\s*=.*$', f'{key} = {value}', text, flags=re.M
        )
        if n == 0:
            text += f'\n{key} = {value}\n'
        elif n != 1:
            raise RuntimeError(f'Duplicate parameter {key}')
    path.write_text(text)


def forced_replay(work):
    # Explicit short insertion/deletion, long deletion, inverted interval,
    # reciprocal terminal transfer and both intra-/inter-chromosome Del-Ins.
    chromosomes = [{'chromosome number': i, 'mutation metadata': []} for i in range(1, 47)]

    def add(ch, kind, pos, length, event, sub='none', pair=0, bases=''):
        chromosomes[ch - 1]['mutation metadata'].append(
            {
                'mutation type': kind,
                'normalized position': pos,
                'position': 0,
                'length': length,
                'event id': event,
                'insertion or deletion': sub,
                'pair': pair,
                'base pairs': bases,
            }
        )

    add(1, 'indel', 0.1, 3, 1, 'in', bases='TGA')
    add(1, 'indel', 0.2, 4, 2, 'del')
    add(1, 'longdel', 0.3, 3500, 3)
    add(1, 'balinv', 0.5, 2500, 4)
    add(1, 'baltrans', 0.8, 3100, 5, pair=2)
    add(2, 'baltrans', 0.8, 1600, 5, pair=1)
    add(3, 'delins', 0.1, 550, 6, 'del', 4)
    add(4, 'delins', 0.3, 550, 6, 'in', 3)
    add(5, 'delins', 0.15, 190, 7, 'del', 5)
    add(5, 'delins', 0.65, 190, 7, 'in', 5)
    path = work / 'forced.json'
    path.write_text(
        json.dumps({'cell id': 'fixed-edit-map-test', 'chromosome metadata': chromosomes})
    )
    return path


def output_digest(dest):
    root = dest / 'fastq'
    md = {p.name: json.loads(p.read_text()) for p in sorted(root.glob('*_mutations.json'))}
    truth = [
        x
        for x in (root / 'mutations.txt').read_text().splitlines()
        if not x.startswith('Mutation file ')
    ]
    fastqs = {p.name: integration.sha(p) for p in sorted(root.glob('*.fastq.gz'))}
    assert fastqs, 'No FASTQs generated'
    return {'metadata': md, 'truth': truth, 'fastq_sha256': fastqs}


def measure(exe, data, dest):
    env = {
        **os.environ,
        'RADISEQ_DATA_DIR': str(data),
        'OMP_NUM_THREADS': '4',
        'OMP_WAIT_POLICY': 'PASSIVE',
    }
    start = time.perf_counter()
    peak_disk = peak_logical = peak_threads = 0
    with (dest / 'run.log').open('w') as log:
        proc = subprocess.Popen(
            [str(exe), 'parameters.txt'], cwd=dest, env=env, stdout=log, stderr=subprocess.STDOUT
        )
        while True:
            try:
                status = Path(f'/proc/{proc.pid}/status').read_text()
                n = re.search(r'^Threads:\s+(\d+)', status, re.M)
                if n:
                    peak_threads = max(peak_threads, int(n[1]))
            except FileNotFoundError:
                pass
            disk = logical = 0
            for p in (dest / 'fastq' / 'temp').glob('*.fa'):
                try:
                    st = p.stat()
                    disk += st.st_blocks * 512
                    logical += st.st_size
                except FileNotFoundError:
                    pass
            peak_disk = max(peak_disk, disk)
            peak_logical = max(peak_logical, logical)
            pid, status, usage = os.wait4(proc.pid, os.WNOHANG)
            if pid:
                proc.returncode = os.waitstatus_to_exitcode(status)
                break
            if time.perf_counter() - start > 300:
                proc.kill()
                proc.wait()
                raise TimeoutError(dest)
            time.sleep(0.015)
    if proc.returncode:
        raise RuntimeError((dest / 'run.log').read_text()[-5000:])
    log = (dest / 'run.log').read_text()
    accounting = re.findall(
        r'Sequencing accounting: .*?requested=(\d+) generated=(\d+) failed=(\d+)', log
    )
    assert accounting and all(a == b and c == '0' for a, b, c in accounting)
    return dict(
        seconds=time.perf_counter() - start,
        peak_rss_bytes=usage.ru_maxrss * 1024,
        cpu_seconds=usage.ru_utime + usage.ru_stime,
        sampled_peak_scratch_allocated_bytes=peak_disk,
        sampled_peak_scratch_logical_bytes=peak_logical,
        sampled_peak_native_threads=peak_threads,
        fragments=sum(int(a) for a, _, _ in accounting),
    )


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
    args = p.parse_args()
    args.out = args.out.resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    baseline = args.baseline.resolve()
    base_data = args.baseline_data.resolve()
    candidate = args.candidate.resolve()
    data = args.data_dir.resolve()
    versions = {
        'baseline': (baseline, base_data, {}),
        'edit_map': (candidate, data, {'mutation_edit_maps': 'true'}),
        'fasta_compat': (candidate, data, {'mutation_edit_maps': 'false'}),
        'budget4': (candidate, data, {'mutation_edit_maps': 'true', 'total_thread_budget': 4}),
        'budget8': (candidate, data, {'mutation_edit_maps': 'true', 'total_thread_budget': 8}),
    }
    results = {
        'baseline_sha256': integration.sha(baseline),
        'candidate_sha256': integration.sha(candidate),
        'method': 'wait4 peak RSS and CPU; scratch allocated/logical and native thread count sampled every 15 ms; serial runs',
        'validation': {},
        'benchmark': {},
    }
    with tempfile.TemporaryDirectory(prefix='radiseq-edits-', dir=args.out) as tmp:
        work = Path(tmp)
        integration.reference(work, 424242)
        replay = forced_replay(work)

        def case(label, version, config, changes):
            dest = work / label
            dest.mkdir()
            exe, dat, settings = versions[version]
            integration.params(work, dest, config, False)
            replace_params(dest, {**settings, **changes})
            metrics = measure(exe, dat, dest)
            digest = output_digest(dest)
            # Keep benchmark logs, not FASTQs / temporary outputs.
            shutil.copy2(dest / 'run.log', args.out / f'{label}.log')
            shutil.rmtree(dest)
            return metrics, digest

        conf = SimpleNamespace(
            threads=4, cells=1, seed=424242, coverage=0.25, indel_frequency=0, sv_frequency=0
        )
        for mode, pair, cov, gc in [
            ('Single', True, 'Uniform', 0),
            ('Single', False, 'MDA', 0.2),
            ('Bulk', True, 'Uniform', 0.2),
            ('Bulk', False, 'Uniform', 0),
        ]:
            label = f'{mode.lower()}_{"pe" if pair else "se"}'
            params = {
                'input_mutations_path': replay,
                'single_or_bulk_sequencing': mode,
                'do_paired_end_sequencing': str(pair),
                'coverage_distribution': cov,
                'degree_of_GC_bias': gc,
            }
            base, expected = case(label + '_baseline', 'baseline', conf, params)
            assert 'fixed-edit-map-test' in str(expected['metadata'])
            for version in ('edit_map', 'fasta_compat'):
                stats, digest = case(label + '_' + version, version, conf, params)
                assert digest == expected, f'FASTQ, truth or metadata changed: {label} {version}'
            results['validation'][label] = {
                'identical_metadata_truth_and_gzip_fastqs': True,
                'forced_events': 7,
                'fragments': base['fragments'],
                'gc_slope': gc,
                'coverage_distribution': cov,
            }
            print('PASS', label, 'baseline = edit map = FASTA compatibility', flush=True)
        for budget in [1, 2, 4, 5, 8]:
            stats, digest = case(
                f'budget_{budget}',
                'edit_map',
                conf,
                {'input_mutations_path': replay, 'total_thread_budget': budget},
            )
            if budget == 1:
                expected_budget = digest
            else:
                assert digest == expected_budget
            assert stats['sampled_peak_native_threads'] <= budget, (budget, stats)
            results['validation'][f'budget_{budget}'] = stats
            print(
                'PASS total budget',
                budget,
                'sampled peak threads',
                stats['sampled_peak_native_threads'],
                flush=True,
            )
        integration.LENGTHS = {k: v * args.scale for k, v in integration.LENGTHS.items()}
        integration.reference(work, 424242)
        conf = SimpleNamespace(
            threads=4,
            cells=args.cells,
            seed=424242,
            coverage=args.coverage,
            indel_frequency=30,
            sv_frequency=25,
        )
        results['workload'] = {
            'haploid_reference_bases': sum(integration.LENGTHS.values()),
            'cells': args.cells,
            'coverage_per_cell': args.coverage,
            'workers_legacy': 4,
            'repeats': args.repeats,
        }
        all_runs = {v: [] for v in versions}
        expected = None
        for repeat in range(args.repeats):
            # Rotate order to reduce systematic cache/temperature effects.
            order = list(versions)
            order = order[repeat % len(order) :] + order[: repeat % len(order)]
            for version in order:
                stats, digest = case(f'bench_{version}_{repeat + 1}', version, conf, {})
                if expected is None:
                    expected = digest
                else:
                    assert digest == expected, f'Benchmark output mismatch: {version}'
                all_runs[version].append(stats)
                print(version, repeat + 1, stats, flush=True)
        for version, runs in all_runs.items():
            results['benchmark'][version] = {
                'runs': runs,
                'median': {k: statistics.median(r[k] for r in runs) for k in runs[0]},
            }
        results['benchmark_identical_metadata_truth_fastqs'] = True
    integration.dump(args.out / 'edit_map_benchmark.json', results)


if __name__ == '__main__':
    main()
