#!/usr/bin/env python3
"""Exercise small queues, paired output ordering and real filesystem failures."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import tempfile

from stages import ROOT, PHASE9, PHASE10, PHASE12, check_identity, check_output_mode, check_phase6, phase6_env


def file_limit():
    # Large enough for the 256 KiB reference mapping, smaller than each mate.
    signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
    resource.setrlimit(resource.RLIMIT_FSIZE, (409600,409600))


def read_pairs(out):
    files = sorted(out.glob('*.fastq*'))
    if len(files) != 2:
        raise ValueError('Expected exactly two mates')
    def read(path):
        data = path.read_bytes()
        if path.suffix == '.gz':
            data = gzip.decompress(data)
        lines = data.splitlines(keepends=True)
        if len(lines) % 4 or not lines or not data.endswith(b'\n'):
            raise ValueError(f'Truncated {path}')
        return [tuple(lines[i:i+4]) for i in range(0,len(lines),4)]
    left, right = map(read,files)
    if len(left) != len(right):
        raise ValueError('Unequal mate counts')
    pairs = list(zip(left,right))
    for r1,r2 in pairs:
        if not (r1[0].endswith(b'/1\n') and r2[0].endswith(b'/2\n') and r1[0][:-3]==r2[0][:-3]):
            raise ValueError('Mates no longer align')
    return pairs


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bins', type=Path, required=True)
    group = p.add_mutually_exclusive_group()
    group.add_argument('--phase10', action='store_true')
    group.add_argument('--phase12', action='store_true')
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        ref = base/'ref.fa'
        ref.write_bytes(b'>test\n'+b'ACGTTGCA'*8000+b'\n')
        digest = hashlib.sha256(ref.read_bytes()).hexdigest()
        identities = {}
        expected = None
        # Different queue capacities keep the same job partition and seed.
        for case,threads,credits,ordered,compressed in (
                ('one',5,1,True,False), ('gzip',8,3,True,True),
                ('fused',4,2,True,False), ('unordered',8,7,False,False),
                ('unordered_gzip',8,7,False,True), ('write_limit',8,2,True,False),
                ('close_limit',8,2,True,True), ('tail',8,24,True,False),
                ('batch_limit',8,24,True,False)):
            if not args.phase12 and case in ('tail','batch_limit'):
                continue
            limited = case.endswith('_limit')
            for name in (PHASE12 if args.phase12 else PHASE10 if args.phase10 else PHASE9):
                env = dict(os.environ, RADISEQ_DATA_DIR=str(ROOT/'radiSeqData'))
                phase6_env(env,name)
                out = base/f'{case}-{name}'
                out.mkdir()
                (out/'sentinel').write_text('keep')
                cfg = base/'settings.txt'
                settings = dict(sequencing_protocol='WGS', enable_sdd_damage=False,
                    enable_mutagen=False, genome_ploidy='haploid', reference_genome_FASTAfile=ref,
                    output_directory_path=out, number_of_cells_in_sample=1,
                    number_of_cells_to_sequence=1, single_or_bulk_sequencing='Bulk',
                    illumina_sequencer='HiSeq2500_v150', read_length=150,
                    do_paired_end_sequencing=True, random_seed=2341,
                    total_read_coverage=12, compress_output=compressed,
                    coverage_distribution='Uniform', degree_of_GC_bias=0,
                    total_thread_budget=threads, number_of_threads=threads,
                    fragments_per_job=13, segment_queue_capacity=1, work_queue_capacity=1,
                    output_queue_capacity=1, max_inflight_blocks=credits,
                    preserve_block_order=ordered, make_summary_report=False)
                # With compression level zero this workload fits in the 1 MiB
                # gzip buffer, so the file-size limit is hit during gzclose.
                if case=='close_limit':
                    settings['gzip_compression_level'] = 0
                cfg.write_text(''.join(f'{k} = {v}\n' for k,v in settings.items()))
                run = subprocess.run([(args.bins/name/'RadiSeq').resolve(),cfg], cwd=base,
                    env=env, capture_output=True, text=True, timeout=45,
                    preexec_fn=file_limit if limited else None)
                if (out/'sentinel').read_text()!='keep' or list(out.glob('.radiseq*')):
                    raise ValueError(f'{name} left staging data or changed an unrelated file')
                if limited:
                    error = 'FASTQ close failed' if compressed else 'FASTQ write failed'
                    if (run.returncode<=0 or error not in run.stdout+run.stderr
                            or set(f.name for f in out.iterdir())!={'sentinel'}):
                        raise ValueError(f'{name} write failure rollback failed\n{run.stdout}{run.stderr}')
                    continue
                if run.returncode:
                    raise RuntimeError(run.stdout+run.stderr)
                manifest = json.loads((out/'simulation_manifest.json').read_text())
                check_phase6(manifest,name)
                check_output_mode(manifest,name,True,threads,compressed)
                check_identity(manifest,identities,digest)
                pairs = read_pairs(out)
                if expected is None:
                    expected = pairs
                if manifest['status']!='complete' or (pairs!=expected if ordered else sorted(pairs)!=sorted(expected)):
                    raise ValueError(f'{case} {name} changed paired FASTQs')
            print('PASS FASTQ',case,flush=True)


if __name__ == '__main__':
    main()
