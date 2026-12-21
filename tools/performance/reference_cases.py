#!/usr/bin/env python3
"""Compare raw FASTA identity, copy order, replay and rejection across phase 7 builds."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

from stages import ROOT, PHASE7, check_phase6, phase6_env


def cases():
    mixed = (b'>a desc \t\r\n'+b'ACgtN\tacGT  \r\n'*2900+
             b'>b\n'+b'ctgA\vTActa\f\n'*3000+b'>c\n'+b'gtTA'*6000+b'TtAC')
    sizes = [26100, 27000, 24004]
    yield 'mixed', mixed, 'paired', 0, sizes, [0,1,2]
    yield 'paired', mixed, 'paired', 1, sizes, [0,0,1,1,2]
    yield 'grouped', mixed, 'grouped', 1, sizes, [0,1,0,1,2]
    # Split a header across a 1 MiB boundary and span another with a single sequence line.
    block = 1 << 20
    data = b'>a\n'+b'A'*(block-5)+b'\n>b\n'+b'gCat'*(block//4+13)
    yield 'boundary', data, 'paired', 0, [block-5,block+52], [0,1]
    for name, data in {
        'digits': b'>a\nAC13G\n', 'empty': b'>a\n\t\n>b\nAAA',
        'duplicate': b'>dup\nCAAA\n>dup\nCGTA', 'no_header': b'CGTA\n>a\nAAA',
        'non_ascii': b'>a\nA\x80C', 'header_nul': b'>a\x00desc\n'+b'ACTG'*5000,
        'missing_id': b'> \t\r\nACGT', 'trailing_header': b'>a\nACGT\n>b',
        'bad_boundary': b'>a\n'+b'A'*(block-3)+b'>b\n'+b'ACGT'*5000,
        'long_id': b'>'+b'x'*65537+b'\nACGT',
    }.items():
        yield name, data, 'paired', 0, [], []


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bins', type=Path, required=True)
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        ref = root/'ref.fa'
        cfg = root/'settings.txt'
        for case, data, order, unpaired, sizes, indices in cases():
            ref.write_bytes(data)
            expected = None
            for name in PHASE7:
                out = root/f'{case}-{name}'
                settings = dict(sequencing_protocol='WGS', enable_sdd_damage=False,
                    enable_mutagen=False, genome_ploidy='diploid' if unpaired else 'haploid',
                    chromosome_order=order, unpaired_chromosomes=unpaired,
                    reference_genome_FASTAfile=ref, output_directory_path=out,
                    number_of_cells_in_sample=1, number_of_cells_to_sequence=1,
                    single_or_bulk_sequencing='Bulk', illumina_sequencer='HiSeq2500_v150',
                    read_length=150, do_paired_end_sequencing=True, random_seed=271828,
                    total_read_coverage=1, compress_output=False, coverage_distribution='Uniform',
                    degree_of_GC_bias=0, total_thread_budget=2, number_of_threads=2,
                    segment_memory_budget_mib=8, make_summary_report=False)
                cfg.write_text(''.join(f'{k} = {v}\n' for k,v in settings.items()))
                env = dict(os.environ, RADISEQ_DATA_DIR=str(ROOT/'radiSeqData'))
                phase6_env(env, name)
                run = subprocess.run([(args.bins/name/'RadiSeq').resolve(),cfg], cwd=root,
                                     env=env, capture_output=True, timeout=60)
                if not indices:
                    if run.returncode <= 0 or list(out.glob('*.fastq')):
                        raise ValueError(f'{name} did not safely reject {case}')
                    continue
                if run.returncode:
                    raise RuntimeError((run.stdout+run.stderr).decode(errors='replace'))
                manifest = json.loads((out/'simulation_manifest.json').read_text())
                check_phase6(manifest, name)
                identity = manifest['reference_identity']
                copies = [dict(source_id='abc'[i], source_index=i, length=sizes[i]) for i in indices]
                if (identity['reference_sha256'] != hashlib.sha256(data).hexdigest()
                        or identity['chromosome_copies'] != copies):
                    raise ValueError(f'{name} invalid identity for {case}')
                hashes = [hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(out.glob('*.fastq'))]
                if expected is None:
                    expected = identity, hashes
                if len(hashes) != 2 or expected != (identity,hashes):
                    raise ValueError(f'{name} output mismatch for {case}')
            print('PASS reference',case)


if __name__ == '__main__':
    main()
