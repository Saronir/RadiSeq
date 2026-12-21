#!/usr/bin/env python3
"""Stress exact replay with indels, artifacts, mixed orientation and short final blocks."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import random
import subprocess
import tempfile
from stages import ROOT, STAGES, PHASE6, PHASE7, PHASE8, PHASE9, check_output_mode, check_identity, phase6_env, check_phase6


def check(path, length):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rb') as f:
        data = f.read()
    lines = data.splitlines()
    if not lines or len(lines) % 4:
        raise ValueError(f'Truncated or empty {path}')
    for i in range(0, len(lines), 4):
        name, seq, plus, q = lines[i:i+4]
        if (not name.startswith(b'@') or plus != b'+' or len(seq) != length
                or len(q) != length or min(q) < 33 or max(q) > 112):
            raise ValueError(f'Invalid record at {path} line {i+1}')
    return len(lines)//4, hashlib.sha256(data).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bins', type=Path, default=ROOT/'objects-native/stages')
    comparison = p.add_mutually_exclusive_group()
    comparison.add_argument('--phase9', action='store_true')
    comparison.add_argument('--phase8', action='store_true')
    comparison.add_argument('--phase7', action='store_true')
    comparison.add_argument('--phase6', action='store_true')
    comparison.add_argument('--errors', type=Path, metavar='PHASE4_BINARY')
    comparison.add_argument('--reverse', type=Path, metavar='PHASE3_BINARY')
    comparison.add_argument('--samplers', type=Path, metavar='PHASE2_BINARY')
    args = p.parse_args()
    stages = ('phase2','binary','avx2','alias','auto') if args.samplers else STAGES
    if args.reverse:
        stages = ('phase3','scalar','avx2','avx512','auto')
    if args.phase6 or args.phase7 or args.phase8 or args.phase9:
        methods = PHASE9 if args.phase9 else PHASE8 if args.phase8 else PHASE7 if args.phase7 else PHASE6
        stages = tuple(methods)
        identities = {}
    if args.errors:
        stages = ('phase4','scalar','bulk','avx2','avx512','auto')
    env = dict(os.environ, RADISEQ_DATA_DIR=str(ROOT/'radiSeqData'))
    env['RADISEQ_BASE_CALL'] = 'scalar'
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        ref = base/'ref.fa'
        rng = random.Random(4307)
        with ref.open('w') as f:
            for index in range(3):
                f.write(f'>record_{index}_with_a_long_label\n')
                for _ in range(360):
                    f.write(''.join(rng.choices('ACGTN', weights=[99,99,99,99,1], k=100))+'\n')
        for paired,mode,length in [(False,'Single',37),(True,'Single',149),
                                   (False,'Bulk',150),(True,'Bulk',150)]:
            expected = {}
            for threads in (1,4,8):
                for name in stages:
                    exe = args.bins/name/'RadiSeq'
                    if args.samplers:
                        exe = args.samplers if name=='phase2' else ROOT/'objects-native/lto/RadiSeq'
                        env['RADISEQ_QUALITY_SAMPLER'] = 'binary' if name=='phase2' else name
                        env['RADISEQ_REVERSE_COMPLEMENT'] = 'scalar'
                    if args.reverse:
                        exe = args.reverse if name=='phase3' else ROOT/'objects-native/lto/RadiSeq'
                        env['RADISEQ_QUALITY_SAMPLER'] = 'avx2'
                        env['RADISEQ_REVERSE_COMPLEMENT'] = 'scalar' if name=='phase3' else name
                    if args.errors:
                        exe = args.errors if name=='phase4' else ROOT/'objects-native/lto/RadiSeq'
                        env['RADISEQ_QUALITY_SAMPLER'] = 'avx2'
                        env['RADISEQ_REVERSE_COMPLEMENT'] = 'avx2'
                        env['RADISEQ_BASE_CALL'] = 'scalar' if name=='phase4' else name
                    if args.phase6 or args.phase7 or args.phase8 or args.phase9:
                        phase6_env(env, name)
                    folder = base/f'{mode}-{length}-{paired}-{threads}-{name}'
                    cfg = base/'settings.txt'
                    settings = dict(sequencing_protocol='WGS', enable_sdd_damage=False,
                        enable_mutagen=False, genome_ploidy='haploid',
                        reference_genome_FASTAfile=ref, output_directory_path=folder,
                        number_of_cells_in_sample=1, number_of_cells_to_sequence=1,
                        single_or_bulk_sequencing=mode, illumina_sequencer='HiSeq2500_v150',
                        read_length=length, do_paired_end_sequencing=paired, random_seed=271828,
                        total_read_coverage=3, compress_output=(threads==4),
                        read_artifacts_rate=0.25, fraction_of_other_oriented_read_pairs=0.5,
                        read1_insertion_error_rate=0.02, read1_deletion_error_rate=0.03,
                        read2_insertion_error_rate=0.03, read2_deletion_error_rate=0.02,
                        coverage_distribution='Uniform', degree_of_GC_bias=0,
                        fragments_per_job=73, total_thread_budget=threads,
                        number_of_threads=threads, segment_memory_budget_mib=8,
                        make_summary_report=False)
                    cfg.write_text(''.join(f'{k} = {v}\n' for k,v in settings.items()))
                    run = subprocess.run([exe.resolve(), cfg], env=env,
                                         cwd=base, capture_output=True, text=True, timeout=60)
                    if run.returncode:
                        raise RuntimeError(run.stdout+run.stderr)
                    manifest = json.loads((folder/'simulation_manifest.json').read_text())
                    files = sorted(folder.glob('*.fastq*'))
                    results = [check(path,length) for path in files]
                    if (len(files) != 1 + paired or manifest['status'] != 'complete'
                            or sum(n for n,_ in results) != sum(manifest['reads_per_cell'])):
                        raise ValueError(f'Unexpected output for {folder}')
                    if args.samplers and name != 'phase2':
                        resolved = 'indexed' if name=='auto' else name
                        if manifest['quality_sampler'] != resolved:
                            raise ValueError(f'Wrong sampler for {folder}')
                    if args.reverse:
                        resolved = {'phase3':'scalar', 'auto':'avx2'}.get(name, name)
                        if (manifest.get('quality_sampler') != 'avx2' or
                                manifest.get('reverse_complement','scalar') != resolved):
                            raise ValueError(f'Unexpected method for {folder}')
                    if args.errors:
                        if (manifest['quality_sampler']!='avx2' or manifest['reverse_complement']!='avx2'
                                or manifest.get('base_call_method','phase4')!=('avx2' if name=='auto' else name)):
                            raise ValueError(f'Unexpected method for {folder}')
                    if args.phase6 or args.phase7 or args.phase8 or args.phase9:
                        check_phase6(manifest, name)
                        if args.phase9:
                            check_output_mode(manifest, name, paired, threads)
                        if args.phase7 or args.phase8 or args.phase9:
                            check_identity(manifest, identities, hashlib.sha256(ref.read_bytes()).hexdigest())
                    # Alias preserves the distribution but permutes the draw-to-Q mapping.
                    group = 'alias' if name=='alias' else 'exact'
                    if expected.setdefault(group,results) != results:
                        raise ValueError(f'Replay mismatch for {folder}: {expected} != {results}')
            print(f'PASS {mode} paired={paired} length={length} across {len(stages)} configurations and 3 budgets')


if __name__ == '__main__':
    main()
