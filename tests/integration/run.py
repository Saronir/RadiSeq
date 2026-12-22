#!/usr/bin/env python3
"""Fresh synthetic RadiSeq -> BWA-MEM2 -> bcftools/Delly integration test."""

import argparse
import collections
import csv
import gzip
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import random
import re
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from contextlib import ExitStack

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
PIPE = HERE / 'pipeline'
TIERS = ('one_read', 'two_read', 'three_read_q30', 'high_confidence_10x')
LENGTHS = {f'chr{i}': (2000000 - round((i - 1) * 1400000 / 21)) // 10 for i in range(1, 23)}
LENGTHS.update(chrX=80000, chrY=50000)


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def dump(path, obj):
    path.write_text(json.dumps(obj, indent=2) + '\n')


def git(*args):
    p = subprocess.run(['git', '-C', str(REPO), *args], text=True, capture_output=True)
    return p.stdout.strip() if p.returncode == 0 else None


def run(args, cwd, log, env=None):
    print('Running', ' '.join(map(str, args)), '\n  log:', log, flush=True)
    with log.open('w') as f:
        subprocess.run(
            list(map(str, args)), cwd=cwd, env=env, stdout=f, stderr=subprocess.STDOUT, check=True
        )


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def reference(work, seed):
    rng = random.Random(seed)
    path = work / 'reference.fa'
    with path.open('w') as f:
        for chrom, length in LENGTHS.items():
            f.write(f'>{chrom}\n')
            seq = ''.join(rng.choices('ACGT', k=length))
            for j in range(0, length, 80):
                f.write(seq[j : j + 80] + '\n')
    # SDD chromosome sizes are in Mbp, autosomes twice, then X and Y.
    copies = [
        n for chrom, n in LENGTHS.items() if chrom not in ('chrX', 'chrY') for _ in range(2)
    ] + [LENGTHS['chrX'], LENGTHS['chrY']]
    sdd = re.sub(
        r'^Chromosome sizes,.*$',
        'Chromosome sizes, 46, ' + ', '.join(f'{n / 1e6:.6f}' for n in copies) + ';',
        (HERE / 'zero_damage.sdd').read_text(),
        flags=re.M,
    )
    (work / 'zero_damage.sdd').write_text(sdd)
    (work / 'actualDose.txt').write_text('\n')
    return path


def params(work, dest, args, control):
    changes = {
        'sddFilePath': '../zero_damage.sdd',
        'actual_dose_delivered_data': '../actualDose.txt',
        'reference_genome_FASTAfile': '../reference.fa',
        'output_directory_path': './fastq',
        'random_seed': args.seed,
        'number_of_threads': args.threads,
        'number_of_cells_in_sample': args.cells,
        'number_of_cells_to_sequence': args.cells,
        'number_of_cells_to_mutate': 0 if control else args.cells,
        'total_read_coverage': args.cells * args.coverage,
        'indel_frequency': 0 if control else args.indel_frequency,
        'structural_variation_frequency': 0 if control else args.sv_frequency,
        'input_mutations_path': 'none',
    }
    # Keep all other parameters from the previously exercised NovaSeq PE150 pilot.
    text = (HERE / 'parameters.template.txt').read_text()
    for k, v in changes.items():
        text, n = re.subn(r'^\s*' + re.escape(k) + r'\s*=.*$', f'{k} = {v}', text, flags=re.M)
        require(n == 1, f'Parameter {k} missing or repeated in template')
    (dest / 'parameters.txt').write_text(text)


def read_record(f):
    h = f.readline()
    if not h:
        return None
    r = (h, f.readline(), f.readline(), f.readline())
    require(all(r) and h.startswith('@') and r[2].startswith('+'), 'Malformed FASTQ record')
    seq, q = r[1].rstrip('\r\n'), r[3].rstrip('\r\n')
    require(
        len(seq) == len(q) == 150 and set(seq) <= set('ACGTN'), 'Invalid sequence or quality length'
    )
    require(min(q) >= "!" and max(q) <= "~", 'Invalid Phred+33 character')
    return r


def qc(fastq, args, low=None, control=False):
    expected = {f'CELL_{i}_R{mate}.fastq.gz' for i in range(args.cells) for mate in (1, 2)}
    require(
        {p.name for p in fastq.glob('*.fastq.gz')} == expected, f'Unexpected FASTQ set in {fastq}'
    )
    if low:
        low.mkdir()
    rows = []
    for i in range(args.cells):
        sample = f'CELL_{i}'
        rng = random.Random(args.seed + i + 100000)
        ids = set()
        n = m = 0
        qmin = 127
        qmax = 0
        with ExitStack() as stack:
            a, b = [
                stack.enter_context(gzip.open(fastq / f'{sample}_R{mate}.fastq.gz', 'rt'))
                for mate in (1, 2)
            ]
            if low:
                c, d = [
                    stack.enter_context(
                        gzip.open(low / f'{sample}_R{mate}.fastq.gz', 'wt', compresslevel=3)
                    )
                    for mate in (1, 2)
                ]
            while True:
                r, s = read_record(a), read_record(b)
                if r is None or s is None:
                    require(r is None and s is None, 'Unequal mate counts')
                    break
                h, j = r[0].strip(), s[0].strip()
                require(
                    h.endswith('/1') and j.endswith('/2') and h[:-2] == j[:-2], 'Mate ID mismatch'
                )
                require(h not in ids, f'Duplicate read ID: {h}')
                ids.add(h)
                for record in (r, s):
                    q = record[3].strip()
                    qmin = min(qmin, ord(min(q)) - 33)
                    qmax = max(qmax, ord(max(q)) - 33)
                n += 1
                if low and rng.random() < args.low_coverage / args.coverage:
                    c.writelines(r)
                    d.writelines(s)
                    m += 1
        diploid = 2 * sum(LENGTHS.values()) - LENGTHS['chrX'] - LENGTHS['chrY']
        ratio = n * 300 / (args.coverage * diploid)
        require(
            0.8 <= ratio <= 1.2,
            f'{sample}: read count outside 20% nominal diploid coverage ({ratio:.3f})',
        )
        if low:
            require(
                m > 0
                and abs(m / n - args.low_coverage / args.coverage)
                <= max(0.005, 0.2 * args.low_coverage / args.coverage),
                'Subsample fraction outside tolerance',
            )
        rows.append(
            dict(
                sample=sample,
                pairs=n,
                matched_pairs=m if low else None,
                raw_bases_per_haploid_bp=n * 300 / sum(LENGTHS.values()),
                nominal_ratio=ratio,
                min_phred=qmin,
                max_phred=qmax,
            )
        )
    return rows


def load_evaluator():
    spec = importlib.util.spec_from_file_location(
        'truth_evaluator', PIPE / '09_radiseq_union_sensitivity_precision.py'
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def truth(fastq, args, control, evaluator):
    raw = fastq / 'mutations.txt'
    require(raw.is_file(), 'RadiSeq did not emit mutation report')
    text = raw.read_text()
    header = next((l for l in text.splitlines() if l.startswith('cell_id\t')), None)
    if control:
        # With zero mutations, current RadiSeq emits only opening/closing lines.
        if header:
            require(not evaluator.load_truth(raw), 'Unexpected mutations in negative control')
        else:
            require(
                not any('\t' in l for l in text.splitlines()),
                'Unrecognized negative-control mutation table',
            )
        empty = fastq / 'empty_truth.tsv'
        empty.write_text(
            'cell_id\tmutated_fasta\tevent_id\tchromosome_number\tcontig\tmutation_type\tsubtype\tstart_0based\tend_0based_exclusive\tlocation_1based\tlength_bp\tpartner_chromosome\tpartner_contig\tpartner_breakpoint_0based\tinserted_bases\tcoordinate_basis\n'
        )
        return empty, {}
    require(header is not None, 'Missing mutation-table header')
    rows = evaluator.load_truth(raw)
    require(rows, 'Empty mutation truth')
    events = evaluator.build_truth_events(rows)
    mapping = {}
    for line in (fastq / 'Run_summary_report.txt').read_text().splitlines():
        match = re.search(r'\|\s*(Mutated_cell_\d+)\s*\|\s*(CELL_\d+)_R1', line)
        if match:
            mapping[match[1]] = match[2]
    require(
        len(mapping) == args.cells and len(set(mapping.values())) == args.cells,
        'Missing or ambiguous cell-to-FASTQ mapping',
    )
    dump(fastq / 'cell_mapping.json', mapping)
    require(
        all(Path(r['mutated_fasta']).stem in mapping for r in rows),
        'Truth references an unsequenced mutated cell',
    )
    counts = collections.Counter(e['type'] for e in events)
    require(
        sum(v for k, v in counts.items() if k.startswith('short_')) > 0, 'No short indels generated'
    )
    require(sum(v for k, v in counts.items() if not k.startswith('short_')) > 0, 'No SVs generated')
    return raw, dict(counts)


def bio(work, name, fastq, truthfile, args, summary):
    result = work / 'results' / name
    result.mkdir(parents=True)
    env = os.environ.copy()
    env.update(
        REF=str(work / 'reference.fa'),
        FASTQ_DIR=str(fastq),
        RESULTS_DIR=str(result),
        SAMPLE_PREFIX='CELL_',
        CELL_START='0',
        CELL_END=str(args.cells - 1),
        SAMPLE_SHEET=str(result / 'samples.tsv'),
        ALIGN_TMP_ROOT=str(result / 'tmp'),
        THREADS_TOTAL=str(args.threads),
        PARALLEL_CELLS='1',
        THREADS_PER_CELL=str(max(1, args.threads - 2)),
        SORT_THREADS='1',
        BUILD_BWAMEM2_INDEX='1',
        MIN_SHORT_INDEL_SIZE='1',
        MAX_SHORT_INDEL_SIZE='10',
        MIN_SV_SIZE='50',
        RUN_SHORT_INDELS='1',
        RUN_DELLY='1',
        FORCE='1',
        INDEL_MIN_MQ='10',
        INDEL_MIN_BQ='10',
        SV_PASS_ONLY='0',
        SV_MIN_QUAL='0',
        HIGH_CONF_MIN_ALT_READS='3',
        HIGH_CONF_MIN_QUAL='30',
        HIGH_CONF_STRICT_MAX_SIZE='10',
    )
    dump(
        result / 'pipeline_environment.json',
        {
            k: env[k]
            for k in (
                'REF',
                'FASTQ_DIR',
                'RESULTS_DIR',
                'CELL_END',
                'THREADS_TOTAL',
                'THREADS_PER_CELL',
                'MIN_SV_SIZE',
                'MAX_SHORT_INDEL_SIZE',
            )
        },
    )
    run(
        [
            'bash',
            PIPE / 'run_100cell_synthetic_bwamem2.sh',
            PIPE / 'config_100cell_synthetic_bwamem2.sh',
        ],
        PIPE,
        result / 'pipeline.log',
        env,
    )
    bams = (result / 'bwamem2_bams.list').read_text().splitlines()
    require(len(bams) == args.cells, 'Missing cell BAMs')
    alignment = []
    for bam in bams:
        subprocess.run(['samtools', 'quickcheck', '-v', bam], check=True)
        total = int(
            subprocess.check_output(['samtools', 'view', '-c', '-F', '2304', bam], text=True)
        )
        mapped = int(
            subprocess.check_output(['samtools', 'view', '-c', '-F', '2308', bam], text=True)
        )
        require(total > 0 and mapped / total >= 0.90, f'Poor primary alignment rate: {bam}')
        alignment.append(
            dict(bam=bam, primary=total, mapped=mapped, mapped_fraction=mapped / total)
        )
    summary['alignment'] = alignment
    summary['metrics'] = {}
    for tier in TIERS:
        out = result / 'truth_metrics' / tier
        run(
            [
                sys.executable,
                PIPE / '09_radiseq_union_sensitivity_precision.py',
                '--truth',
                truthfile,
                '--vcf',
                f'bcftools={result}/indels/cohort.bwamem2.short_indels.{tier}.vcf.gz',
                '--vcf',
                f'Delly={result}/sv/cohort.delly.sv_only.vcf.gz',
                '--indel-max',
                '10',
                '--outdir',
                out,
            ],
            PIPE,
            result / f'evaluation_{tier}.log',
        )
        with (out / 'overall_metrics.csv').open() as f:
            summary['metrics'][tier] = [r for r in csv.DictReader(f) if r['source'] == 'UNION']
    if name == 'mutated_high':
        metrics = {r['category']: r for r in summary['metrics']['one_read']}
        for category, threshold in [
            ('indels_1_to_max', args.min_indel_sensitivity),
            ('structural_variants', args.min_sv_sensitivity),
        ]:
            row = metrics[category]
            require(int(row['truth_events']) > 0, f'No evaluated truth for {category}')
            require(
                float(row['sensitivity']) >= threshold,
                f'{category} sensitivity below smoke threshold {threshold}: {row["sensitivity"]}',
            )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, default=None, help='New run directory (must not exist)')
    p.add_argument('--radiseq', type=Path, default=REPO / 'RadiSeq')
    p.add_argument('--data-dir', type=Path, default=REPO / 'radiSeqData')
    p.add_argument('--threads', type=int, default=min(8, os.cpu_count() or 1))
    p.add_argument('--cells', type=int, default=2)
    p.add_argument('--seed', type=int, default=424242)
    p.add_argument('--coverage', type=float, default=10)
    p.add_argument('--low-coverage', type=float, default=1)
    p.add_argument('--indel-frequency', type=float, default=20)
    p.add_argument('--sv-frequency', type=float, default=12)
    p.add_argument('--min-indel-sensitivity', type=float, default=0.05)
    p.add_argument('--min-sv-sensitivity', type=float, default=0.01)
    p.add_argument(
        '--simulation-only',
        action='store_true',
        help='Explicitly skip external tools; NOT a full integration pass',
    )
    p.add_argument('--no-control', action='store_true')
    a = p.parse_args()
    require(
        a.threads >= 1
        and a.cells >= 1
        and a.seed > 0
        and 0 < a.low_coverage < a.coverage
        and a.indel_frequency > 0
        and a.sv_frequency > 0,
        'Invalid run parameters',
    )
    require(
        all(0 <= x <= 1 for x in (a.min_indel_sensitivity, a.min_sv_sensitivity)),
        'Invalid sensitivity threshold',
    )
    a.radiseq = a.radiseq.resolve()
    a.data_dir = a.data_dir.resolve()
    require(
        a.radiseq.is_file() and os.access(a.radiseq, os.X_OK), 'Compile RadiSeq first (make -j)'
    )
    require((a.data_dir / 'NovaSeq6000_R1.txt').is_file(), 'Invalid RADISEQ_DATA_DIR')
    if not a.simulation_only:
        missing = [t for t in ('bwa-mem2', 'samtools', 'bcftools', 'delly') if not shutil.which(t)]
        require(
            not missing, 'Missing required tools: ' + ', '.join(missing) + ' (see environment.yml)'
        )
    work = (
        a.out
        or REPO / 'integration-results' / datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    ).resolve()
    if not a.simulation_only:
        require(" " not in str(work), "IGV batch export requires an output path without spaces")
    work.mkdir(parents=True, exist_ok=False)
    # Relative input paths keep the generated parameter files portable.
    summary = {
        'status': 'RUNNING',
        'git_commit': git('rev-parse', 'HEAD'),
        'git_status': git('status', '--porcelain'),
        'executable': str(a.radiseq),
        'executable_sha256': sha(a.radiseq),
        'parameters': vars(a).copy(),
        'datasets': {},
        'tools': {},
    }
    summary['parameters'] = {
        k: str(v) if isinstance(v, Path) else v for k, v in summary['parameters'].items()
    }
    for t, cmd in [
        ('bwa-mem2', ['bwa-mem2', 'version']),
        ('samtools', ['samtools', '--version']),
        ('bcftools', ['bcftools', '--version']),
        ('delly', ['delly', '--version']),
    ]:
        if shutil.which(t):
            proc = subprocess.run(cmd, text=True, capture_output=True)
            summary['tools'][t] = (proc.stdout + proc.stderr).strip()[:2000]
    start = time.monotonic()
    dump(work / 'report.json', summary)
    try:
        ref = reference(work, a.seed)
        summary['reference_sha256'] = sha(ref)
        ev = load_evaluator()
        datasets = []
        for name, control in [('mutated_high', False)] + (
            [] if a.no_control else [('negative_control', True)]
        ):
            dest = work / name
            dest.mkdir()
            params(work, dest, a, control)
            env = os.environ.copy()
            env['RADISEQ_DATA_DIR'] = str(a.data_dir)
            run([a.radiseq, 'parameters.txt'], dest, dest / 'radiseq.log', env)
            fq = dest / 'fastq'
            tf, counts = truth(fq, a, control, ev)
            low = None if control else work / 'matched_low'
            qcrows = qc(fq, a, low, control)
            summary['datasets'][name] = {
                'truth_counts': counts,
                'fastq_qc': qcrows,
                'truth_sha256': sha(tf),
            }
            datasets.append((name, fq, tf))
            if low:
                shutil.copy2(tf, low / 'mutations.txt')
                shutil.copy2(fq / 'cell_mapping.json', low / 'cell_mapping.json')
                datasets.append(('matched_low', low, low / 'mutations.txt'))
                summary['datasets']['matched_low'] = {
                    'truth_counts': counts,
                    'truth_sha256': sha(low / 'mutations.txt'),
                    'fastq_pairs': {r['sample']: r['matched_pairs'] for r in qcrows},
                }
            dump(work / 'report.json', summary)
        if not a.simulation_only:
            for name, fq, tf in datasets:
                bio(work, name, fq, tf, a, summary['datasets'][name])
                dump(work / 'report.json', summary)
        summary['status'] = 'SIMULATION_ONLY_PASS' if a.simulation_only else 'INTEGRATION_PASS'
    except BaseException as e:
        summary['status'] = 'FAIL'
        summary['error'] = str(e)
        raise
    finally:
        summary['elapsed_seconds'] = round(time.monotonic() - start, 2)
        dump(work / 'report.json', summary)
        print('Report:', work / 'report.json', flush=True)


if __name__ == '__main__':
    main()
