#!/usr/bin/env python3
"""Controlled INDUCE-seq benchmark; Linux wait4 RSS, /proc thread + scratch sampling."""

import argparse
import hashlib
import json
import os
import random
import re
import shutil
import statistics
import subprocess
import tempfile
import time
from pathlib import Path
from test_induce_seq import HERE, REPO, inputs, run, end_rows, fragments, fastq


def fixture(w, scale, cells, dsbs):
    inputs(w, cells=cells)
    lengths = [10000 * scale, 12000 * scale, 14000 * scale]
    assert lengths[0] > dsbs * 500 + 500
    rng = random.Random(493)
    table = bytes(b'ACGT'[i % 4] for i in range(256))
    with (w / 'ref.fa').open('wb') as f:
        for i, n in enumerate(lengths):
            f.write(f'>chr{i + 1}\n'.encode())
            for start in range(0, n, 800000):
                seq = rng.randbytes(min(n - start, 800000)).translate(table)
                f.write(b'\n'.join(seq[j : j + 80] for j in range(0, len(seq), 80)) + b'\n')
    h = (HERE / 'zero_damage.sdd').read_text()
    h = re.sub(
        r'^Chromosome sizes,.*$',
        f'Chromosome sizes, 3, ' + ', '.join(f'{n / 1e6:.6f}' for n in lengths) + ';',
        h,
        flags=re.M,
    )
    h = re.sub(
        r'^Damage and primary count,.*$',
        f'Damage and primary count, {2 * cells * dsbs}, {cells};',
        h,
        flags=re.M,
    )
    with (w / 'damage.sdd').open('w') as f:
        f.write(h)
        for c in range(cells):
            for j in range(dsbs):
                pos = 500 + j * 500 + (c % 10) * 10
                f.write(f'{2 if j == 0 else 0},0;\t1,0;\t1,1,1,0;\t{pos};\tx;\tz;\t1,1,1/4,1,1;\n')
    # Single nonzero bin, no upstream CDF tie, no overlaps, no read-through.
    (w / 'fragments.txt').write_text('210 1\n')
    return sum(lengths)


def measure(exe, data, dest, threads):
    env = {
        **os.environ,
        'RADISEQ_DATA_DIR': str(data),
        'OMP_NUM_THREADS': str(threads),
        'OMP_THREAD_LIMIT': str(threads),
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
                m = re.search(r'^Threads:\s+(\d+)', status, re.M)
                if m:
                    peak_threads = max(peak_threads, int(m[1]))
            except FileNotFoundError:
                pass
            disk = logical = 0
            for p in (dest / 'output' / 'temp').rglob('*'):
                try:
                    if p.is_file():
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
            time.sleep(0.01)
    if proc.returncode:
        raise RuntimeError((dest / 'run.log').read_text()[-5000:])
    return dict(
        seconds=time.perf_counter() - start,
        peak_rss_bytes=usage.ru_maxrss * 1024,
        cpu_seconds=usage.ru_utime + usage.ru_stime,
        sampled_peak_scratch_allocated_bytes=peak_disk,
        sampled_peak_scratch_logical_bytes=peak_logical,
        sampled_peak_native_threads=peak_threads,
    )


def validate(d, cells, dsbs):
    out = hashlib.sha256()
    for c in range(1, cells + 1):
        ends = end_rows(d, c)
        frags = fragments(d, c)
        reads = fastq(d, c)
        assert len(ends) == dsbs and len(frags) == len(reads) == 2 * dsbs
        for f, r in zip(frags, reads):
            assert (
                abs(f[2] - f[3]) + 1 == 200
                and len(r[1]) == len(r[3]) == 150
                and set(r[1]) <= set('ACGT')
            )
        for x in ends + frags:
            out.update(str(x).encode())
        for x in reads:
            out.update(x[1].encode())
    return out.hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--upstream', required=True, type=Path)
    p.add_argument('--upstream-data', required=True, type=Path)
    p.add_argument('--candidate', type=Path, default=REPO / 'RadiSeq')
    p.add_argument('--candidate-data', type=Path, default=REPO / 'radiSeqData')
    p.add_argument('--out', required=True, type=Path)
    p.add_argument('--scale', type=int, default=1000)
    p.add_argument('--cells', type=int, default=4)
    p.add_argument('--dsbs', type=int, default=5000)
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--repeats', type=int, default=3)
    a = p.parse_args()
    a.out = a.out.resolve()
    a.out.mkdir()
    versions = {
        'upstream': (a.upstream.resolve(), a.upstream_data.resolve()),
        'candidate': (a.candidate.resolve(), a.candidate_data.resolve()),
    }
    result = {
        'method': 'alternating serial runs; wall clock and wait4 RSS/CPU, 10 ms /proc + scratch sampling; fixture generation/validation excluded',
        'versions': {
            k: {'binary_sha256': hashlib.sha256(v[0].read_bytes()).hexdigest()}
            for k, v in versions.items()
        },
        'runs': {k: [] for k in versions},
    }
    with tempfile.TemporaryDirectory(prefix='fixture-', dir=a.out) as tmp:
        w = Path(tmp)
        length = fixture(w, a.scale, a.cells, a.dsbs)
        result['workload'] = dict(
            reference_bases=length,
            cells=a.cells,
            dsbs_per_cell=a.dsbs,
            reads_per_cell=2 * a.dsbs,
            read_length=150,
            threads=a.threads,
            repeats=a.repeats,
        )
        expected = None
        for i in range(a.repeats):
            for k in list(versions) if i % 2 == 0 else list(reversed(versions)):
                exe, data = versions[k]
                d = run(
                    w,
                    f'{k}-{i + 1}',
                    exe,
                    data,
                    cells=a.cells,
                    threads=a.threads,
                    old=k == 'upstream',
                    prepare_only=True,
                    read_length=150,
                )
                m = measure(exe, data, d, a.threads)
                digest = validate(d, a.cells, a.dsbs)
                if expected is None:
                    expected = digest
                assert digest == expected, (k, digest, expected)
                m['truth_and_read_sequence_sha256'] = digest
                result['runs'][k].append(m)
                print(k, i + 1, m, flush=True)
                shutil.copy2(d / 'run.log', a.out / f'{k}-{i + 1}.log')
                shutil.rmtree(d)
        result['median'] = {
            k: {
                x: statistics.median(r[x] for r in rows)
                for x in rows[0]
                if x != 'truth_and_read_sequence_sha256'
            }
            for k, rows in result['runs'].items()
        }
        b, c = (result['median'][k] for k in versions)
        result['comparison'] = {
            'wall_speedup': b['seconds'] / c['seconds'],
            'peak_rss_reduction_percent': 100 * (1 - c['peak_rss_bytes'] / b['peak_rss_bytes']),
            'sampled_scratch_reduction_percent': 100
            * (
                1
                - c['sampled_peak_scratch_allocated_bytes']
                / max(1, b['sampled_peak_scratch_allocated_bytes'])
            ),
            'identical_truth_and_read_sequence': True,
        }
    (a.out / 'benchmark.json').write_text(json.dumps(result, indent=2) + '\n')
    print(result['comparison'], flush=True)


if __name__ == '__main__':
    main()
