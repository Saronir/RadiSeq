#!/usr/bin/env python3
"""Release safety gates: use synthetic references, never a user's output files."""

import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import resource
import signal
import subprocess
import tempfile
import time
from types import SimpleNamespace
import run as integration
import test_induce_seq as induce
from test_sdd_compat import damage_fixture


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--radiseq', type=Path, default=integration.REPO / 'RadiSeq')
    ap.add_argument('--data-dir', type=Path, default=integration.REPO / 'radiSeqData')
    args = ap.parse_args()
    exe = args.radiseq.resolve()
    data = args.data_dir.resolve()
    env = {**os.environ, 'RADISEQ_DATA_DIR': str(data)}
    with tempfile.TemporaryDirectory(prefix='radiseq-release-safety-') as tmp:
        w = Path(tmp)
        ref = integration.reference(w, 424242)
        header = (w / 'zero_damage.sdd').read_text()

        def setup(name, changes=None, mutagen=False, coverage=0.02):
            d = w / name
            d.mkdir()
            config = SimpleNamespace(
                threads=4,
                cells=1,
                seed=424242,
                coverage=coverage,
                indel_frequency=10,
                sv_frequency=5,
            )
            integration.params(w, d, config, not mutagen)
            param = d / 'parameters.txt'
            text = param.read_text()
            for key, value in (changes or {}).items():
                text, n = re.subn(
                    r'^\s*' + re.escape(key) + r'\s*=.*$', f'{key} = {value}', text, flags=re.M
                )
                if not n:
                    text += f'\n{key} = {value}\n'
            param.write_text(text)
            return d

        def invoke(d, error=None, preexec=None):
            r = subprocess.run(
                [str(exe), 'parameters.txt'],
                cwd=d,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=180,
                preexec_fn=preexec,
            )
            (d / 'run.log').write_text(r.stdout)
            if error is None:
                assert r.returncode == 0, (d.name, r.stdout[-4000:])
            else:
                assert r.returncode != 0 and error in r.stdout, (d.name, r.stdout[-4000:])
            return d / 'fastq'

        def clean(out):
            assert (
                not list(out.glob('.radiseq-stage-*')) and not (out / '.radiseq.lock').exists()
            ), list(out.iterdir())

        def incomplete(out):
            clean(out)
            assert not (out / 'simulation_manifest.json').exists()

        def manifest(out):
            m = json.loads((out / 'simulation_manifest.json').read_text())
            assert m['status'] == 'complete'
            clean(out)
            for item in m['outputs']:
                assert (out / item['name']).stat().st_size == item['bytes']
            return m

        a = setup('gzip')
        out = invoke(a)
        m = manifest(out)
        assert (
            m['reference_identity']['reference_sha256']
            == hashlib.sha256(ref.read_bytes()).hexdigest()
        )
        assert (
            m['effective_seed'] == 424242
            and m['reference_identity']['chromosome_copies'][0]['source_id'] == 'chr1'
        )
        b = setup('plain', {'compress_output': 'False'})
        plain = invoke(b)
        manifest(plain)
        for f in out.glob('*.fastq.gz'):
            assert gzip.decompress(f.read_bytes()) == (plain / f.name[:-3]).read_bytes()
        assert (
            not list(plain.glob('*.fastq.gz'))
            and '.fastq.gz' not in (plain / 'Run_summary_report.txt').read_text()
        )
        print(
            'PASS completion manifest, reference SHA-256, ordered chromosome metadata, plain vs gzip WGS',
            flush=True,
        )
        # A second run never changes completed outputs.
        before = {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in out.iterdir() if p.is_file()
        }
        invoke(a, error='already contains simulation_manifest.json')
        assert before == {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in out.iterdir() if p.is_file()
        }
        d = setup('collision')
        out2 = d / 'fastq'
        out2.mkdir()
        victim = out2 / 'mutations.txt'
        victim.write_text('preserve this')
        invoke(d, error='refusing overwrite')
        incomplete(out2)
        assert list(out2.iterdir()) == [victim] and victim.read_text() == 'preserve this'
        d = setup('lock')
        out2 = d / 'fastq'
        (out2 / '.radiseq.lock').mkdir(parents=True)
        (out2 / '.radiseq.lock' / 'sentinel').write_text('keep')
        invoke(d, error='Cannot acquire output lock')
        assert (out2 / '.radiseq.lock' / 'sentinel').read_text() == 'keep'
        d = setup('prefix', {'output_FASTQ_filename_prefix': '../escape'})
        invoke(d, error='must be a filename prefix')
        assert not list(d.glob('escape*'))
        print(
            'PASS completed rerun, collision, existing lock and path traversal protection',
            flush=True,
        )
        # Legacy same-length but different reference cannot replay new JSON.
        d = setup('mut', mutagen=True)
        out = invoke(d)
        manifest(out)
        truth = out / 'Mutated_cell_1_mutations.json'
        md = json.loads(truth.read_text())
        assert (
            md['reference_identity']['reference_sha256']
            == hashlib.sha256(ref.read_bytes()).hexdigest()
        )
        changed = w / 'changed.fa'
        s = ref.read_text()
        pos = s.index('\n') + 1
        changed.write_text(s[:pos] + ('A' if s[pos] != 'A' else 'C') + s[pos + 1 :])
        assert changed.stat().st_size == ref.stat().st_size
        settings = {
            'input_mutations_path': truth,
            'indel_frequency': 0,
            'structural_variation_frequency': 0,
            'reference_genome_FASTAfile': '../changed.fa',
        }
        d = setup('bad_replay', settings, mutagen=True)
        incomplete(invoke(d, error='Mutation replay reference identity mismatch'))
        md.pop('reference_identity')
        legacy = w / 'legacy.json'
        legacy.write_text(json.dumps(md))
        d = setup(
            'legacy_strict',
            {
                **settings,
                'input_mutations_path': legacy,
                'reference_genome_FASTAfile': '../reference.fa',
                'require_reference_identity': 'True',
            },
            mutagen=True,
        )
        incomplete(invoke(d, error='Legacy mutation JSON lacks reference identity'))
        d = setup(
            'legacy_permitted',
            {
                **settings,
                'input_mutations_path': legacy,
                'reference_genome_FASTAfile': '../reference.fa',
            },
            mutagen=True,
        )
        manifest(invoke(d))
        assert 'original reference cannot be verified' in (d / 'run.log').read_text()
        print(
            'PASS reference-bound mutation replay, strict legacy rejection and explicit legacy warning',
            flush=True,
        )
        # Equal total length, different individual chromosome sizes.
        copies = [n for n in list(integration.LENGTHS.values())[:-2] for _ in range(2)] + list(
            integration.LENGTHS.values()
        )[-2:]
        altered = copies.copy()
        altered[0] += 1000
        altered[1] += 1000
        altered[2] -= 1000
        altered[3] -= 1000
        assert sum(altered) == sum(copies)

        def sdd_header(lengths):
            return re.sub(
                r'^Chromosome sizes,.*$',
                'Chromosome sizes, 46, ' + ', '.join(f'{n / 1e6:.6f}' for n in lengths) + ';',
                header,
                flags=re.M,
            )

        (w / 'zero_damage.sdd').write_text(sdd_header(altered))
        d = setup('equal_total', {'sdd_reference_length_policy': 'exact'})
        incomplete(invoke(d, error='lengths significantly different'))
        # Within tolerance but a real site beyond the reference must still fail.
        altered = copies.copy()
        altered[0] += 1000
        altered[1] += 1000
        (w / 'zero_damage.sdd').write_text(
            damage_fixture(sdd_header(altered), 1).replace('10000;', f'{copies[0] + 20};')
        )
        d = setup('bad_damage', {'acceptable_difference_in_seq_length_percent': 10})
        incomplete(invoke(d, error='SDD damage coordinate outside reference chromosome'))
        (w / 'zero_damage.sdd').write_text(header)
        print(
            'PASS per-chromosome mismatch even at equal total length; out-of-reference damage rejected',
            flush=True,
        )
        # Output-stage error after a resource failure; keep user files.
        d = setup('file_limit')
        out = d / 'fastq'
        out.mkdir()
        (out / 'sentinel').write_text('safe')

        def limit():
            signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
            resource.setrlimit(resource.RLIMIT_FSIZE, (65536, 65536))

        invoke(d, error='RadiSeq file I/O failed', preexec=limit)
        incomplete(out)
        assert (out / 'sentinel').read_text() == 'safe'
        # Signal during a high-coverage run, after acquisition of the run lock.
        d = setup('interrupt', coverage=100)
        out = d / 'fastq'
        with (d / 'run.log').open('w') as f:
            proc = subprocess.Popen(
                [str(exe), 'parameters.txt'], cwd=d, env=env, stdout=f, stderr=subprocess.STDOUT
            )
            try:
                deadline = time.monotonic() + 20
                while (
                    not (out / '.radiseq.lock').exists()
                    and proc.poll() is None
                    and time.monotonic() < deadline
                ):
                    time.sleep(0.005)
                assert proc.poll() is None and (out / '.radiseq.lock').exists(), (
                    'Run exited before signal test'
                )
                proc.send_signal(signal.SIGTERM)
                assert proc.wait(timeout=60) != 0
            finally:
                if proc.poll() is None:
                    proc.kill()
                    proc.wait()
        incomplete(out)
        assert (
            not list(out.glob('*.fastq*'))
            and 'Simulation interrupted' in (d / 'run.log').read_text()
        )
        print('PASS file-size resource failure and SIGTERM roll back staging', flush=True)
        # Fresh cache, cache-only use, same-length wrong reference and corruption.
        iw = w / 'induce'
        iw.mkdir()
        induce.inputs(iw)
        a = induce.run(iw, 'cache', exe, data, induce_seq_genome_fasta_path='../bound.fa')
        meta = iw / 'bound.fa.radiseq.json'
        cache = iw / 'bound.fa'
        j = json.loads(meta.read_text())
        assert j['cache_sha256'] == hashlib.sha256(cache.read_bytes()).hexdigest()
        b = induce.run(
            iw,
            'cache_only',
            exe,
            data,
            induce_seq_genome_fasta_path='../bound.fa',
            reference_genome_FASTAfile='../missing.fa',
        )
        assert induce.digest(a) == induce.digest(b)
        s = (iw / 'ref.fa').read_text()
        pos = s.index('\n') + 1
        (iw / 'changed.fa').write_text(s[:pos] + ('A' if s[pos] != 'A' else 'C') + s[pos + 1 :])
        d = induce.run(
            iw,
            'wrong_ref',
            exe,
            data,
            induce_seq_genome_fasta_path='../bound.fa',
            reference_genome_FASTAfile='../changed.fa',
            expect_error=True,
        )
        assert 'cache reference identity mismatch' in (d / 'run.log').read_text()
        incomplete(d / 'output')
        s = cache.read_text()
        pos = s.index('\n') + 1
        cache.write_text(s[:pos] + ('A' if s[pos] != 'A' else 'C') + s[pos + 1 :])
        d = induce.run(
            iw, 'corrupt', exe, data, induce_seq_genome_fasta_path='../bound.fa', expect_error=True
        )
        assert 'cache checksum mismatch' in (d / 'run.log').read_text()
        incomplete(d / 'output')
        meta.unlink()
        d = induce.run(
            iw, 'unbound', exe, data, induce_seq_genome_fasta_path='../bound.fa', expect_error=True
        )
        assert 'Unbound INDUCE-seq cache' in (d / 'run.log').read_text()
        incomplete(d / 'output')
        print(
            'PASS cache-only verified reuse, wrong source, tampered and unbound caches rejected',
            flush=True,
        )
        # Zero means select a new seed once, then that exact seed can replay the run.
        a = setup('auto', {'random_seed': 0})
        out = invoke(a)
        m = manifest(out)
        assert m['requested_seed'] == 0 and m['effective_seed'] > 0
        b = setup('auto_replay', {'random_seed': m['effective_seed']})
        out2 = invoke(b)
        assert {
            f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in out.glob('*.fastq.gz')
        } == {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in out2.glob('*.fastq.gz')}
        print('PASS automatic seed is recorded and reproduces FASTQs', flush=True)
        print('RELEASE_SAFETY_PASS', flush=True)


if __name__ == '__main__':
    main()
