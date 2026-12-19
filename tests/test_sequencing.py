"""Integration checks for all four sequencer paths; only the standard library."""
import gzip
import os
from pathlib import Path
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def records(path, length=5):
    with gzip.open(path, 'rt') as stream:
        lines = stream.read().splitlines()
    assert len(lines) % 4 == 0, path
    result = []
    for i in range(0, len(lines), 4):
        name, seq, plus, quality = lines[i:i+4]
        assert name.startswith('@') and plus == '+'
        assert len(seq) == len(quality) == length, (name, seq, quality)
        assert set(seq) <= set('ACGTN')
        assert all(33 <= ord(q) <= 112 for q in quality)
        result.append((name, seq, quality))
    assert len({r[0] for r in result}) == len(result), 'duplicate read IDs'
    return result


def run(path, mode, paired, threads=4, gc='0.01', mda='uniform', indel='0.2', profile='test', env=None, expected=10240):
    args = [str(ROOT/'objects/sequencing_smoke'), str(path), mode, str(paired).lower(), str(threads), gc, mda, indel, str(ROOT/'radiSeqData'/profile) if not Path(profile).is_absolute() else profile]
    res = subprocess.run(args, capture_output=True, text=True, timeout=30, env={**os.environ, **(env or {})})
    assert res.returncode == 0, res.stdout+res.stderr
    count = int(re.search(r'READ_COUNT=(\d+)', res.stdout)[1])
    assert count == expected, (count, expected, res.stdout, res.stderr)
    r1_files = sorted(path.glob('*_R1.fastq.gz'))
    assert len(r1_files) == (2 if mode == 'single' else 1)
    output = []
    for r1 in r1_files:
        first = records(r1, int((env or {}).get("RADISEQ_TEST_LENGTH",5)))
        r2 = r1.with_name(r1.name.replace('_R1.', '_R2.'))
        if paired:
            second = records(r2, int((env or {}).get("RADISEQ_TEST_LENGTH",5)))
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
    for mode in ('single', 'bulk'):
        for paired in (False, True):
            for threads in (1, 4):
                run(tmp/f'{mode}-{paired}-{threads}', mode, paired, threads)
                print(f'PASS {mode}, paired={paired}, threads={threads}')
    for paired in (False, True):
        run(tmp/f'mda-{paired}', 'single', paired, mda='mda')
        print(f'PASS MDA paired={paired}')
    for paired in (False, True):
        run(tmp/f'extreme-{paired}', 'single', paired, gc='0', indel='1')
        print(f'PASS extreme indels paired={paired}')
    for profile,length in (('HiSeq1000',100),('HiSeq2000',100),('HiSeq2500_v125',125),('HiSeq2500_v150',150),('HiSeqX',150),('NovaSeq6000',151),('test',5)):
        expected = round(100*512/length)//2*2
        run(tmp/f'profile-{profile}', 'bulk', True, profile=profile, gc='0', indel='0', env={'RADISEQ_TEST_LENGTH':str(length)}, expected=expected)
        print(f'PASS profile {profile}')
    a = run(tmp/'repeat-a', 'bulk', True)
    b = run(tmp/'repeat-b', 'bulk', True)
    assert a == b
    print('PASS fixed seed and fixed thread count reproducibility')
    for mode in ('single', 'bulk'):
        for paired in (False, True):
            # Many 4096-fragment jobs per cell force the bounded in-flight
            # window to cycle repeatedly; compare 1 vs 4 worker scheduling.
            env = {'RADISEQ_TEST_COVERAGE':'1000'}
            a = run(tmp/f'queue-{mode}-{paired}-1', mode, paired, threads=1, env=env, expected=102400)
            b = run(tmp/f'queue-{mode}-{paired}-4', mode, paired, threads=4, env=env, expected=102400)
            assert a == b, (mode, paired, 'worker-count-dependent output')
            print(f'PASS multi-block queue / cross-thread replay: {mode}, paired={paired}')
    run(tmp/'empty-record', 'bulk', True, env={'RADISEQ_TEST_EMPTY':'1'})
    print('PASS bulk FASTA empty-header indexing')
    run(tmp/'zero-reads', 'bulk', True, env={'RADISEQ_TEST_COVERAGE':'0.0001'}, expected=0)
    print('PASS empty gzip streams')
    dist = tmp/'fragment-distribution.txt'
    dist.write_text('10 1\n15 3\n25 1\n')
    run(tmp/'fragment-file', 'bulk', True, env={'RADISEQ_TEST_FRAGMENT_FILE':str(dist)})
    print('PASS file-based fragment distribution')
    profile = tmp/'constant'
    for mate in (1,2):
        Path(f'{profile}_R{mate}.txt').write_text(''.join(f'. {i} 40\n. {i} 100\n' for i in range(5)))
    output = run(tmp/'phred', 'single', True, profile=str(profile), gc='0', indel='0')
    assert all(q == 'IIIII' for _,_,q in output)
    print('PASS Phred+33 exact quality encoding')
    Path(f'{profile}_R1.txt').write_text('. 0 40\n. 0 0\n')
    args=[str(ROOT/'objects/sequencing_smoke'),str(tmp/'invalid'),'single','false','1','0','uniform','0',str(profile)]
    result=subprocess.run(args,capture_output=True,text=True,timeout=10)
    assert result.returncode != 0 and 'Invalid cumulative quality frequencies' in result.stderr, result.stderr
    print('PASS malformed profile rejected')
