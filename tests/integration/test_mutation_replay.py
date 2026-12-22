#!/usr/bin/env python3
"""Test MutaGen fixed-seed generation and saved JSON replay without external callers."""

import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
from types import SimpleNamespace
import run as integration


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--radiseq', type=Path, default=integration.REPO / 'RadiSeq')
    parser.add_argument('--data-dir', type=Path, default=integration.REPO / 'radiSeqData')
    args = parser.parse_args()
    exe = args.radiseq.resolve()
    data = args.data_dir.resolve()
    env = {**os.environ, 'RADISEQ_DATA_DIR': str(data)}
    with tempfile.TemporaryDirectory(prefix='radiseq-replay-') as tmp:
        work = Path(tmp)
        integration.reference(work, 424242)
        evaluator = integration.load_evaluator()

        def simulate(name, threads, coverage, seed=424242, replay=None, expected_error=None):
            dest = work / name
            dest.mkdir()
            conf = SimpleNamespace(
                threads=threads,
                cells=1,
                seed=seed,
                coverage=coverage,
                indel_frequency=30,
                sv_frequency=25,
            )
            integration.params(work, dest, conf, False)
            param = dest / 'parameters.txt'
            if replay is not None:
                text = param.read_text()
                for key, val in {
                    'input_mutations_path': replay,
                    'indel_frequency': 0,
                    'structural_variation_frequency': 0,
                }.items():
                    text, n = re.subn(r'^' + key + r'\s*=.*$', f'{key} = {val}', text, flags=re.M)
                    assert n == 1, key
                param.write_text(text)
            log = dest / 'radiseq.log'
            with log.open('w') as f:
                result = subprocess.run(
                    [str(exe), 'parameters.txt'],
                    cwd=dest,
                    env=env,
                    stdout=f,
                    stderr=subprocess.STDOUT,
                    timeout=180,
                )
            if expected_error:
                assert result.returncode != 0 and expected_error in log.read_text(), (
                    log.read_text()[-4000:]
                )
                return
            assert result.returncode == 0, log.read_text()[-4000:]
            fq = dest / 'fastq'
            metadata = fq / 'Mutated_cell_1_mutations.json'
            truth = evaluator.load_truth(fq / 'mutations.txt')
            assert truth, 'No truth rows generated'
            md = json.loads(metadata.read_text())
            assert all(
                not c['chromosome A sequence'] and not c['chromosome B sequence']
                for c in md['chromosome metadata']
            )
            return metadata, md, truth, [integration.sha(p) for p in sorted(fq.glob('*.fastq.gz'))]

        a = simulate('a', 1, 0.25)
        b = simulate('b', 4, 0.25)
        assert a[1:] == b[1:], 'Fixed-seed metadata, truth or FASTQs changed with threads'
        print(
            'PASS identical mutation JSON, truth rows and compressed FASTQs with 1 vs 4 workers',
            flush=True,
        )
        c = simulate('c', 4, 0.5)
        assert a[1:3] == c[1:3], 'Coverage changed mutation population'
        print('PASS mutation population invariant to coverage', flush=True)
        d = simulate('replay', 2, 0.25, seed=424242, replay=a[0])
        assert a[1:] == d[1:], 'Saved JSON did not replay the same metadata, truth and FASTQs'
        print('PASS JSON replay with zero generation frequencies', flush=True)
        simulate(
            'invalid',
            2,
            0.25,
            replay=work / 'missing.json',
            expected_error='Invalid input_mutations_path',
        )
        print('PASS missing replay path rejected', flush=True)


if __name__ == '__main__':
    main()
