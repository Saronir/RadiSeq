"""Integration checks for all four sequencer paths; only the standard library."""

import gzip
import os
from pathlib import Path
import re
import resource
import signal
import subprocess
import tempfile
import zlib

ROOT = Path(__file__).resolve().parents[1]


def records(path, length=5):
    with gzip.open(path, 'rt') as stream:
        lines = stream.read().splitlines()
    assert len(lines) % 4 == 0, path
    result = []
    for i in range(0, len(lines), 4):
        name, seq, plus, quality = lines[i : i + 4]
        assert name.startswith('@') and plus == '+'
        assert len(seq) == len(quality) == length, (name, seq, quality)
        assert set(seq) <= set('ACGTN')
        assert all(33 <= ord(q) <= 112 for q in quality)
        result.append((name, seq, quality))
    assert len({r[0] for r in result}) == len(result), 'duplicate read IDs'
    return result


def run(
    path,
    mode,
    paired,
    threads=4,
    gc='0.01',
    mda='uniform',
    indel='0.2',
    profile='test',
    env=None,
    expected=10240,
):
    args = [
        str(ROOT / 'objects/sequencing_smoke'),
        str(path),
        mode,
        str(paired).lower(),
        str(threads),
        gc,
        mda,
        indel,
        str(ROOT / 'radiSeqData' / profile) if not Path(profile).is_absolute() else profile,
    ]
    res = subprocess.run(
        args, capture_output=True, text=True, timeout=30, env={**os.environ, **(env or {})}
    )
    assert res.returncode == 0, res.stdout + res.stderr
    cap = int((env or {}).get('RADISEQ_TEST_segment_memory_budget_mib', '0'))
    if cap:
        stats = re.findall(
            r'peak_charged_bytes=(\d+) peak_contexts=(\d+) waits=(\d+) live_bytes=(\d+)', res.stdout
        )
        assert stats and all(
            int(peak) <= cap * 2**20 and int(live) == 0 for peak, _, _, live in stats
        ), res.stdout
    count = int(re.search(r'READ_COUNT=(\d+)', res.stdout)[1])
    assert count == expected, (count, expected, res.stdout, res.stderr)
    r1_files = sorted(path.glob('*_R1.fastq.gz'))
    assert len(r1_files) == (2 if mode == 'single' else 1)
    output = []
    for r1 in r1_files:
        first = records(r1, int((env or {}).get("RADISEQ_TEST_LENGTH", 5)))
        r2 = r1.with_name(r1.name.replace('_R1.', '_R2.'))
        if paired:
            second = records(r2, int((env or {}).get("RADISEQ_TEST_LENGTH", 5)))
            assert all(x[0].endswith('/1') for x in first)
            assert all(x[0].endswith('/2') for x in second)
            assert [x[0][:-2] for x in first] == [x[0][:-2] for x in second]
            output.extend(second)
        else:
            assert not r2.exists()
        output.extend(first)
    assert len(output) == count
    return output


with tempfile.TemporaryDirectory() as directory:
    tmp = Path(directory)
    result = subprocess.run(
        [str(ROOT / 'objects/sequencing_smoke'), '--statistical-models', str(tmp / 'models')],
        capture_output=True,
        text=True,
        timeout=90,
    )
    print(result.stdout, end='')
    assert result.returncode == 0, result.stderr
    for mode in ('single', 'bulk'):
        for paired in (False, True):
            for threads in (1, 4):
                run(tmp / f'{mode}-{paired}-{threads}', mode, paired, threads)
                print(f'PASS {mode}, paired={paired}, threads={threads}')
    for paired in (False, True):
        run(tmp / f'mda-{paired}', 'single', paired, mda='mda')
        print(f'PASS MDA paired={paired}')
    for paired in (False, True):
        run(tmp / f'extreme-{paired}', 'single', paired, gc='0', indel='1')
        print(f'PASS extreme indels paired={paired}')
    for profile, length in (
        ('HiSeq1000', 100),
        ('HiSeq2000', 100),
        ('HiSeq2500_v125', 125),
        ('HiSeq2500_v150', 150),
        ('HiSeqX', 150),
        ('NovaSeq6000', 151),
        ('test', 5),
    ):
        expected = round(100 * 512 / length) // 2 * 2
        run(
            tmp / f'profile-{profile}',
            'bulk',
            True,
            profile=profile,
            gc='0',
            indel='0',
            env={'RADISEQ_TEST_LENGTH': str(length)},
            expected=expected,
        )
        print(f'PASS profile {profile}')
    a = run(tmp / 'repeat-a', 'bulk', True)
    b = run(tmp / 'repeat-b', 'bulk', True)
    assert a == b
    print('PASS fixed seed and fixed thread count reproducibility')
    for mode in ('single', 'bulk'):
        for paired in (False, True):
            # Many 4096-fragment jobs per cell force the bounded in-flight
            # window to cycle repeatedly; compare 1 vs 4 worker scheduling.
            env = {'RADISEQ_TEST_COVERAGE': '1000'}
            a = run(
                tmp / f'queue-{mode}-{paired}-1', mode, paired, threads=1, env=env, expected=102400
            )
            b = run(
                tmp / f'queue-{mode}-{paired}-4', mode, paired, threads=4, env=env, expected=102400
            )
            assert a == b, (mode, paired, 'worker-count-dependent output')
            print(f'PASS multi-block queue / cross-thread replay: {mode}, paired={paired}')
    run(tmp / 'empty-record', 'bulk', True, env={'RADISEQ_TEST_EMPTY': '1'})
    print('PASS bulk FASTA empty-header indexing')
    run(tmp / 'zero-reads', 'bulk', True, env={'RADISEQ_TEST_COVERAGE': '0.0001'}, expected=0)
    print('PASS empty gzip streams')
    dist = tmp / 'fragment-distribution.txt'
    dist.write_text('10 1\n15 3\n25 1\n')
    run(tmp / 'fragment-file', 'bulk', True, env={'RADISEQ_TEST_FRAGMENT_FILE': str(dist)})
    print('PASS file-based fragment distribution')
    profile = tmp / 'constant'
    for mate in (1, 2):
        Path(f'{profile}_R{mate}.txt').write_text(
            ''.join(f'. {i} 40\n. {i} 100\n' for i in range(5))
        )
    output = run(tmp / 'phred', 'single', True, profile=str(profile), gc='0', indel='0')
    assert all(q == 'IIIII' for _, _, q in output)
    print('PASS Phred+33 exact quality encoding')
    Path(f'{profile}_R1.txt').write_text('. 0 40\n. 0 0\n')
    args = [
        str(ROOT / 'objects/sequencing_smoke'),
        str(tmp / 'invalid'),
        'single',
        'false',
        '1',
        '0',
        'uniform',
        '0',
        str(profile),
    ]
    result = subprocess.run(args, capture_output=True, text=True, timeout=10)
    assert result.returncode != 0 and 'Invalid cumulative quality frequencies' in result.stderr, (
        result.stderr
    )
    print('PASS malformed profile rejected')
    for scores, counts in [('10 20', '1 -1'), ('10 20', '1 2junk'), ('10 20junk', '1 2')]:
        Path(f'{profile}_R1.txt').write_text(f'. 0 {scores}\n. 0 {counts}\n')
        result = subprocess.run(args, capture_output=True, text=True, timeout=10)
        assert result.returncode != 0 and (
            'Invalid cumulative quality frequencies' in result.stderr
            or 'Invalid quality scores' in result.stderr
        ), result.stderr
    print('PASS malformed numeric quality tokens rejected')

    # Queue configuration is operational, not just parsed. One credit forces
    # back-pressure even with many workers; order and compression do not change reads.
    knobs = {
        'RADISEQ_TEST_fragments_per_job': '127',
        'RADISEQ_TEST_segment_queue_capacity': '1',
        'RADISEQ_TEST_work_queue_capacity': '1',
        'RADISEQ_TEST_output_queue_capacity': '1',
        'RADISEQ_TEST_max_inflight_blocks': '1',
        'RADISEQ_TEST_gzip_compression_level': '0',
    }
    a = run(tmp / 'knobs-a', 'single', True, threads=1, env=knobs)
    b = run(
        tmp / 'knobs-b',
        'single',
        True,
        threads=4,
        env={**knobs, 'RADISEQ_TEST_gzip_compression_level': '9'},
    )
    assert a == b
    print('PASS configurable queues / back-pressure / compression invariance')
    b = run(
        tmp / 'knobs-unordered',
        'single',
        True,
        threads=4,
        env={
            **knobs,
            'RADISEQ_TEST_max_inflight_blocks': '8',
            'RADISEQ_TEST_preserve_block_order': 'false',
        },
    )
    assert sorted(a) == sorted(b)
    print('PASS unordered output keeps mates and read multiset')
    # Exercise inline / fused queues with one credit, a one-block output
    # queue, and ordered vs relaxed output using the same block seeds.
    for budget in (1, 2, 4, 5, 8):
        env = {**knobs, 'RADISEQ_TEST_total_thread_budget': str(budget)}
        c = run(tmp / f'total-budget-{budget}', 'single', True, threads=4, env=env)
        assert a == c
    print('PASS total thread budgets 1/2/4/5/8 with one-credit queues')
    c = run(
        tmp / 'fused-unordered',
        'single',
        True,
        threads=4,
        env={
            **knobs,
            'RADISEQ_TEST_total_thread_budget': '4',
            'RADISEQ_TEST_max_inflight_blocks': '4',
            'RADISEQ_TEST_output_queue_capacity': '4',
            'RADISEQ_TEST_preserve_block_order': 'false',
        },
    )
    assert sorted(a) == sorted(c)
    print('PASS fused unordered wave preserves read multiset and mates')
    # Exercise real gzip member boundaries, including empty output. The same
    # block partition must decode identically regardless of scheduling.
    for mode, paired, budget, level, credits in (
        ('single', False, 4, 0, 1),
        ('single', True, 8, 9, 8),
        ('bulk', False, 8, 1, 4),
        ('bulk', True, 8, 3, 1),
        ('bulk', True, 2, 3, 1),
    ):
        label = f'{mode}-{paired}-{budget}'
        env = {
            **knobs,
            'RADISEQ_TEST_total_thread_budget': str(budget),
            'RADISEQ_TEST_gzip_compression_level': str(level),
            'RADISEQ_TEST_max_inflight_blocks': str(credits),
        }
        serial = tmp / f'serial-{label}'
        parallel = tmp / f'parallel-{label}'
        run(serial, mode, paired, env={**env, 'RADISEQ_FASTQ_MODE': 'buffer'})
        run(parallel, mode, paired, env={**env, 'RADISEQ_FASTQ_MODE': 'parallel-gzip'})
        for path in serial.glob('*.fastq.gz'):
            data = (parallel / path.name).read_bytes()
            assert gzip.decompress(data) == gzip.decompress(path.read_bytes())
            decoder = zlib.decompressobj(31)
            decoder.decompress(data)
            assert decoder.eof and bool(decoder.unused_data) == (budget != 2)
    env = {'RADISEQ_FASTQ_MODE': 'parallel-gzip', 'RADISEQ_TEST_COVERAGE': '0.0001'}
    run(tmp / 'empty-parallel', 'bulk', True, env=env, expected=0)
    for path in (tmp / 'empty-parallel').glob('*.fastq.gz'):
        assert zlib.decompress(path.read_bytes(), 31) == b''
    unordered = run(
        tmp / 'unordered-parallel',
        'single',
        True,
        env={
            **knobs,
            'RADISEQ_FASTQ_MODE': 'parallel-gzip',
            'RADISEQ_TEST_max_inflight_blocks': '8',
            'RADISEQ_TEST_preserve_block_order': 'false',
        },
    )
    assert sorted(unordered) == sorted(a)
    print('PASS parallel gzip member boundaries, fallback, order, empty streams and exact replay')

    # Make an incompressible-size level-zero member exceed the filesystem
    # limit. A failed write must wake blocked queues and discard both mates.
    def limit_gzip():
        signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
        resource.setrlimit(resource.RLIMIT_FSIZE, (32768, 32768))

    path = tmp / 'gzip-write-limit'
    args = [
        str(ROOT / 'objects/sequencing_smoke'),
        str(path),
        'bulk',
        'true',
        '4',
        '0',
        'uniform',
        '0',
        str(ROOT / 'radiSeqData/test'),
    ]
    env = {
        **os.environ,
        **knobs,
        'RADISEQ_FASTQ_MODE': 'parallel-gzip',
        'RADISEQ_TEST_total_thread_budget': '8',
    }
    res = subprocess.run(
        args, env=env, capture_output=True, text=True, timeout=15, preexec_fn=limit_gzip
    )
    assert res.returncode > 0 and 'FASTQ write failed' in res.stderr, res.stderr
    assert not list(path.glob('*.fastq*'))
    print('PASS parallel gzip write failure wakes workers and removes partial files')

    # Two large contexts cannot coexist under a 1 MiB budget. Exercise
    # all four modes, MDA/GC auxiliary bytes, one credit, and multiple workers.
    for mode in ('single', 'bulk'):
        for paired in (False, True):
            env = {
                'RADISEQ_TEST_SEGMENT_BP': '600000',
                'RADISEQ_TEST_COVERAGE': '0.05',
                'RADISEQ_TEST_fragments_per_job': '127',
                'RADISEQ_TEST_max_inflight_blocks': '1',
            }
            mda = 'mda' if mode == 'single' else 'uniform'
            a = run(
                tmp / f'bytes-off-{mode}-{paired}',
                mode,
                paired,
                threads=1,
                mda=mda,
                env={**env, 'RADISEQ_TEST_segment_memory_budget_mib': '0'},
                expected=6000,
            )
            b = run(
                tmp / f'bytes-on-{mode}-{paired}',
                mode,
                paired,
                threads=4,
                mda=mda,
                env={**env, 'RADISEQ_TEST_segment_memory_budget_mib': '1'},
                expected=6000,
            )
            assert a == b, (mode, paired, 'byte budget changed reads')
            print(f'PASS byte budget / exact replay: {mode}, paired={paired}')
    # A rare valid fragment must be sampled conditionally, not lost in rejection.
    d = tmp / 'rare-valid.txt'
    d.write_text('510 0.000000000000001\n511 0\n512 0\n513 1\n')
    run(
        tmp / 'rare-valid',
        'single',
        True,
        env={'RADISEQ_TEST_FRAGMENT_FILE': str(d), 'RADISEQ_TEST_max_attempts_per_fragment': '1'},
        gc='0',
        indel='0',
    )
    print('PASS conditional fragment sampling on rare feasible lengths')

    def reject(label, env, message, gc="0"):
        path = tmp / label
        args = [
            str(ROOT / 'objects/sequencing_smoke'),
            str(path),
            'single',
            'true',
            '4',
            gc,
            'uniform',
            '0',
            str(ROOT / 'radiSeqData/test'),
        ]
        res = subprocess.run(
            args, capture_output=True, text=True, timeout=10, env={**os.environ, **env}
        )
        assert res.returncode != 0 and message in res.stderr, (res.stdout, res.stderr)
        assert not list(path.glob('*.fastq.gz')), 'partial FASTQ not cleaned up'

    reject(
        'oversize-segment',
        {
            'RADISEQ_TEST_SEGMENT_BP': '1100000',
            'RADISEQ_TEST_COVERAGE': '0.01',
            'RADISEQ_TEST_segment_memory_budget_mib': '1',
        },
        'exceeds segment_memory_budget_mib',
    )
    reject(
        'invalid-segment-budget',
        {'RADISEQ_TEST_segment_memory_budget_mib': '-1'},
        'Invalid value for segment_memory_budget_mib',
    )
    print('PASS oversize and invalid byte budget rejected')
    d = tmp / 'blocked-worker.txt'
    d.write_text('256 1\n257 1\n')
    path = tmp / 'cancel-budget'
    args = [
        str(ROOT / 'objects/sequencing_smoke'),
        str(path),
        'single',
        'true',
        '4',
        '0.01',
        'uniform',
        '0',
        str(ROOT / 'radiSeqData/test'),
    ]
    res = subprocess.run(
        args,
        capture_output=True,
        text=True,
        timeout=15,
        env={
            **os.environ,
            'RADISEQ_TEST_CANCEL': '1',
            'RADISEQ_TEST_SEGMENT_BP': '600000',
            'RADISEQ_TEST_COVERAGE': '0.05',
            'RADISEQ_TEST_segment_memory_budget_mib': '1',
            'RADISEQ_TEST_FRAGMENT_FILE': str(d),
            'RADISEQ_TEST_max_attempts_per_fragment': '100000',
        },
    )
    assert res.returncode != 0 and 'Fragment retry limit exhausted' in res.stderr, (
        res.stdout,
        res.stderr,
    )
    assert not list(path.glob('*.fastq.gz'))
    print('PASS worker cancellation wakes byte-budget loader and cleans FASTQ')
    d = tmp / 'infeasible.txt'
    d.write_text('600 1\n601 1\n')
    reject('infeasible', {'RADISEQ_TEST_FRAGMENT_FILE': str(d)}, 'Unsequenceable segment')
    print('PASS infeasible fragment distribution fails and removes partial outputs')
    reject('strict-short', {'RADISEQ_TEST_SHORT': '1'}, 'Unsequenceable segment')
    print('PASS strict coverage fails for short segment')
    run(
        tmp / 'allowed-short',
        'single',
        True,
        env={'RADISEQ_TEST_SHORT': '1', 'RADISEQ_TEST_maximum_fraction_failed_fragments': '0.02'},
    )
    print('PASS explicit small coverage deficit tolerated')
    reject(
        'excess-short',
        {'RADISEQ_TEST_SHORT': '1', 'RADISEQ_TEST_maximum_fraction_failed_fragments': '0.001'},
        'Sequencing coverage failure',
    )
    print('PASS excessive coverage deficit rejected')
    reject(
        'invalid-thread-budget',
        {'RADISEQ_TEST_total_thread_budget': '-1'},
        'Invalid value for total_thread_budget',
    )
    for budget in (1, 4):
        reject(
            f'tight-budget-short-{budget}',
            {'RADISEQ_TEST_SHORT': '1', 'RADISEQ_TEST_total_thread_budget': str(budget)},
            'Unsequenceable segment',
        )
    d = tmp / 'blocked-worker.txt'
    for budget in (1, 4):
        reject(
            f'tight-budget-worker-failure-{budget}',
            {
                'RADISEQ_TEST_CANCEL': '1',
                'RADISEQ_TEST_SEGMENT_BP': '600000',
                'RADISEQ_TEST_COVERAGE': '0.05',
                'RADISEQ_TEST_segment_memory_budget_mib': '1',
                'RADISEQ_TEST_FRAGMENT_FILE': str(d),
                'RADISEQ_TEST_max_attempts_per_fragment': '100000',
                'RADISEQ_TEST_total_thread_budget': str(budget),
            },
            'Fragment retry limit exhausted',
            gc='0.01',
        )
    print('PASS inline/fused cancellation and invalid thread budget')
    reject(
        'invalid-queue',
        {'RADISEQ_TEST_fragments_per_job': '0'},
        'Invalid value for fragments_per_job',
    )
    reject(
        'invalid-compression',
        {'RADISEQ_TEST_gzip_compression_level': '10'},
        'Invalid value for gzip_compression_level',
    )
    reject(
        'invalid-deficit',
        {'RADISEQ_TEST_maximum_fraction_failed_fragments': 'nan'},
        'Invalid value for maximum_fraction_failed_fragments',
    )
    print('PASS invalid configuration rejected')
    d = tmp / 'duplicates.txt'
    d.write_text('10 1\n10 2\n25 1\n')
    reject(
        'duplicate-fragment-length',
        {'RADISEQ_TEST_FRAGMENT_FILE': str(d)},
        'Duplicate fragment distribution length',
    )
    print('PASS duplicate empirical fragment lengths rejected')
    subprocess.run([str(ROOT / 'objects/sequencing_smoke'), '--gc-fraction'], check=True)
