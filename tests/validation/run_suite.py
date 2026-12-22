#!/usr/bin/env python3
"""Repeatable synthetic SDD / MutaGen / INDUCE-seq validation with plots."""

import argparse
import collections as C
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import random
import re
import shutil
import signal
import subprocess
import sys
import time

import psutil
from diagnostics import (
    require,
    dump,
    tsv,
    read_fasta,
    scan_fastq,
    check_mates,
    induce_truth,
    alignment_stats,
    fastq,
)

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
sys.path.insert(0, str(REPO / 'tests/integration'))
import run as legacy


def make_inputs(work, seed, cells, dsbs, scale):
    legacy.LENGTHS = {k: v * scale for k, v in legacy.LENGTHS.items()}
    ref = legacy.reference(work, seed)
    seqs = read_fasta(ref)
    copies = [
        dict(name=k, length=len(s))
        for k, s in seqs.items()
        for _ in range(1 if k in ('chrX', 'chrY') else 2)
    ]
    header = (work / 'zero_damage.sdd').read_text()
    header = re.sub(r'^Dose or fluence,.*$', 'Dose or fluence, 1.0;', header, flags=re.M)
    events = []
    lines = []
    for cell in range(1, cells + 1):
        first = True
        for idx, copy in enumerate(copies):
            L = copy['length']
            spacing = (L - 4000) // (dsbs + 1)
            require(spacing >= 2500, 'Too many DSBs per chromosome for isolated fixture')
            for j in range(dsbs):
                pos = 2000 + (j + 1) * spacing + (cell - 1) * 13
                require(pos + 1000 < L, 'Too many cells for isolated fixture')
                for kind, loc, damage in [
                    ('DSB', pos, '1,1,1/4,1,1'),
                    ('BASE', pos - 600, '2,1,1/3,1,1'),
                    ('SSB', pos + 650, '1,1,1'),
                ]:
                    lines.append(
                        f'{2 if first else 0},0;\t1,0;\t1,{idx + 1},1,0;\t{loc};\tx;\tz;\t{damage};\n'
                    )
                    first = False
                    events.append(
                        dict(
                            cell=cell,
                            copy_index=idx,
                            chromosome=copy['name'],
                            position=loc,
                            kind=kind,
                        )
                    )
    header = re.sub(
        r'^Damage and primary count,.*$',
        f'Damage and primary count, {len(lines)}, {cells};',
        header,
        flags=re.M,
    )
    (work / 'damage.sdd').write_text(header + ''.join(lines))
    (work / 'fragments.txt').write_text('209 0\n210 1\n211 0\n')
    (work / 'retain.csv').write_text('bp,probability\n1,1\n10000,1\n')
    (work / 'quality.txt').write_text(
        ''.join(f'.\t{i}\t79\t\n.\t{i}\t10000000\t\n' for i in range(150))
    )
    fixture = dict(cells=cells, copies=copies, events=events)
    dump(work / 'fixture.json', fixture)
    tsv(work / 'sdd_truth.tsv', events)
    return ref, seqs, fixture


def settings(a, name, threads, out):
    p = dict(
        sequencing_protocol='WGS',
        enable_sdd_damage='False',
        enable_mutagen='False',
        genome_ploidy='diploid',
        chromosome_order='paired',
        unpaired_chromosomes=2,
        number_chromo=0,
        sddFilePath='none',
        reference_genome_FASTAfile=os.path.relpath(a.work / 'reference.fa', out),
        output_directory_path='./fastq',
        number_of_cells_in_sample=a.cells,
        number_of_cells_to_sequence=a.cells,
        number_of_cells_to_mutate=0,
        structural_variation_frequency=0,
        indel_frequency=0,
        input_mutations_path='none',
        random_seed=a.seed,
        total_thread_budget=threads,
        number_of_threads=threads,
        single_or_bulk_sequencing='Single',
        illumina_sequencer='NovaSeq6000',
        read_length=150,
        do_paired_end_sequencing='True',
        total_read_coverage=a.cells * a.coverage,
        coverage_distribution='Uniform',
        degree_of_GC_bias=0,
        compress_output='True',
        gzip_compression_level=3,
        make_summary_report='True',
        sdd_reference_length_policy='exact',
    )
    if name.startswith('sdd') or name.startswith('induce'):
        for k in ('genome_ploidy', 'chromosome_order', 'unpaired_chromosomes', 'number_chromo'):
            p.pop(k)
        p.update(enable_sdd_damage='True', sddFilePath=os.path.relpath(a.work / 'damage.sdd', out))
    if name == 'mutagen':
        p.update(
            enable_mutagen='True',
            number_of_cells_to_mutate=a.cells,
            structural_variation_frequency=a.sv_frequency,
            indel_frequency=a.indel_frequency,
            proportion_balanced_inversions=0.475,
            proportion_balanced_translocations=0.254,
            proportion_long_deletions=0.169,
            proportion_delins=0.102,
            min_balanced_inversion_length=50,
            max_balanced_inversion_length=10000,
            min_balanced_translocation_length=1000,
            max_balanced_translocation_length=10000,
            min_long_deletion_length=1000,
            max_long_deletion_length=10000,
            min_delins_length=100,
            max_delins_length=1000,
            min_indel_length=1,
            max_indel_length=10,
        )
    if name.startswith('induce'):
        p.update(
            sequencing_protocol='INDUCE',
            do_paired_end_sequencing='False',
            generate_reads='True',
            output_dsbs='True',
            output_sequenced_dsbs='True',
            DSB_threshold_in_bp=10,
        )
        if name == 'induce_controlled':
            p.update(
                illumina_sequencer='Custom',
                custom_read1_quality_profile_path=os.path.relpath(a.work / 'quality.txt', out),
                custom_read2_quality_profile_path=os.path.relpath(a.work / 'quality.txt', out),
                read1_insertion_error_rate=0,
                read1_deletion_error_rate=0,
                dsb_end_fragment_size_distribution_path=os.path.relpath(
                    a.work / 'fragments.txt', out
                ),
                probability_of_sequencing_path=os.path.relpath(a.work / 'retain.csv', out),
                probability_of_sequencing_multiplier=1,
                P5_adapter_length=10,
                remove_strands_with_SSBs='False',
            )
    return p


def bytes_under(path):
    total = 0
    seen = set()
    for root, dirs, files in os.walk(path):
        for f in files:
            try:
                s = (Path(root) / f).stat()
                key = (s.st_dev, s.st_ino)
                if key not in seen:
                    total += s.st_size
                    seen.add(key)
            except FileNotFoundError:
                pass
    return total


def command(a, argv, cwd, log, env=None, stdout_file=None, monitor_dir=None):
    """Linux process-group watchdog. Sampling, not a cgroup hard memory limit."""
    argv = list(map(str, argv))
    log.parent.mkdir(parents=True, exist_ok=True)
    timing = log.with_suffix(log.suffix + '.time')
    t0 = time.monotonic()
    peak = peak_thr = peak_disk = 0
    samples = []
    abort = None
    wrapped = [a.gnu_time, '-f', '%U %S %M', '-o', str(timing), *argv]
    print('Running', ' '.join(argv[:4]), '->', log, flush=True)
    with log.open('w') as f:
        f.write('COMMAND: ' + repr(argv) + '\n')
        f.flush()
        dest = stdout_file.open('wb') if stdout_file else None
        p = subprocess.Popen(
            wrapped, cwd=cwd, env=env, stdout=dest or f, stderr=f, start_new_session=True
        )
        try:
            proc = psutil.Process(p.pid)
            while p.poll() is None:
                rss = thr = 0
                try:
                    tree = proc.children(recursive=True)
                except psutil.Error:
                    tree = []
                for child in tree:
                    try:
                        rss += child.memory_info().rss
                        thr += child.num_threads()
                    except psutil.Error:
                        pass
                disk = bytes_under(monitor_dir) if monitor_dir else 0
                elapsed = time.monotonic() - t0
                peak = max(peak, rss)
                peak_thr = max(peak_thr, thr)
                peak_disk = max(peak_disk, disk)
                samples.append(
                    dict(
                        seconds=round(elapsed, 4),
                        tree_rss_bytes=rss,
                        native_threads=thr,
                        output_tree_logical_bytes=disk,
                    )
                )
                if elapsed > a.timeout:
                    abort = 'timeout'
                elif rss > a.max_rss_gib * 2**30:
                    abort = 'sampled process-tree RSS limit'
                elif psutil.virtual_memory().available < a.min_available_gib * 2**30:
                    abort = 'available memory floor'
                elif shutil.disk_usage(cwd).free < a.min_free_gib * 2**30:
                    abort = 'free disk floor'
                if abort:
                    break
                time.sleep(0.05)
            if abort:
                raise RuntimeError(abort)
        except BaseException:
            if p.poll() is None:
                try:
                    os.killpg(p.pid, signal.SIGTERM)
                except ProcessLookupError:
                    pass
                try:
                    p.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    pass
                # Descendants may outlive the wrapper; terminate the group too.
                try:
                    os.killpg(p.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                p.wait()
            raise
        finally:
            if dest:
                dest.close()
            tsv(log.with_suffix(log.suffix + '.samples.tsv'), samples)
    wall = time.monotonic() - t0
    require(p.returncode == 0, f'Command failed ({p.returncode}); see {log}')
    vals = timing.read_text().strip().split()
    require(len(vals) == 3, 'Unexpected GNU time output')
    metrics = dict(
        wall_seconds=wall,
        user_cpu_seconds=float(vals[0]),
        system_cpu_seconds=float(vals[1]),
        gnu_time_max_rss_kib=int(vals[2]),
        sampled_peak_tree_rss_bytes=peak,
        sampled_peak_native_threads=peak_thr,
        sampled_peak_output_tree_logical_bytes=peak_disk,
        sample_count=len(samples),
    )
    if hasattr(a, 'command_metrics'):
        a.command_metrics.append(
            dict(log=str(log.relative_to(a.work)), command=repr(argv), **metrics)
        )
        tsv(a.work / 'command_metrics.tsv', a.command_metrics)
    return metrics


def digest_outputs(out):
    result = {}
    for p in sorted(out.iterdir()):
        if p.name.endswith(('.fastq.gz', '.fastq', '.csv', '_mutations.json')):
            with gzip.open(p, 'rb') if p.suffix == '.gz' else p.open('rb') as f:
                result[p.name] = hashlib.file_digest(f, 'sha256').hexdigest()
    return result


def verify_manifest(out, refhash):
    m = json.loads((out / 'simulation_manifest.json').read_text())
    require(m['status'] == 'complete', 'Missing completion status')
    require(m['reference_identity']['reference_sha256'] == refhash, 'Reference manifest mismatch')
    for r in m['outputs']:
        require((out / r['name']).stat().st_size == r['bytes'], 'Output manifest size mismatch')
    require(
        not (out / '.radiseq.lock').exists() and not list(out.glob('.radiseq-stage-*')),
        'Stale transaction',
    )
    return m


def inspect_run(a, name, d, fixture, seqs, m):
    out = d / 'fastq'
    expected = {}
    result = {}
    paired = not name.startswith('induce')
    files = sorted(out.glob('*.fastq.gz'))
    if not paired:
        result['induce'], expected = induce_truth(
            out, fixture, seqs, 150, name == 'induce_controlled'
        )
        require(
            {p.name for p in files} == {f'CELL_{i}_R1.fastq.gz' for i in range(1, a.cells + 1)},
            'Unexpected INDUCE files',
        )
    else:
        require(
            {p.name for p in files}
            == {f'CELL_{i}_R{j}.fastq.gz' for i in range(a.cells) for j in (1, 2)},
            'Unexpected WGS files',
        )
        for i in range(a.cells):
            check_mates(out / f'CELL_{i}_R1.fastq.gz', out / f'CELL_{i}_R2.fastq.gz')
    q = []
    for f in files:
        cell = f.name.split('_R')[0]
        row = scan_fastq(
            f,
            150,
            expected.get(cell),
            exact_sequence=name == 'induce_controlled',
            allow_short=name == 'induce_empirical',
        )
        if name == 'induce_controlled':
            require(row['sequence_mismatches'] == 0, 'Controlled INDUCE sequence oracle failed')
        q.append(row)
    result['fastq'] = q
    if not paired:
        require(
            all(row['reads'] == len(expected[row['file'].split('_R')[0]]) for row in q),
            'INDUCE captured/FASTQ count mismatch',
        )
    require(
        sum(x['reads'] for x in q) == sum(m['reads_per_cell']), 'Manifest/FASTQ read count mismatch'
    )
    require(
        set(m['selected_cell_ids']) == set(range(1, a.cells + 1))
        and len(m['selected_cell_ids']) == a.cells,
        'Unexpected selected biological cells',
    )
    if name == 'control':
        legacy.truth(out, a, True, legacy.load_evaluator())
    text = (d / 'radiseq.log').read_text()
    result['sequencing_accounting'] = [
        dict(cell=c, requested=int(r), generated=int(g), failed=int(f), attempts=int(t))
        for c, r, g, f, t in re.findall(
            r'Sequencing accounting: (\S+) requested=(\d+) generated=(\d+) failed=(\d+) attempts=(\d+)',
            text,
        )
    ]
    result['segment_accounting'] = [
        dict(
            cell=c,
            budget_bytes=int(b),
            peak_charged_bytes=int(p),
            peak_contexts=int(n),
            waits=int(w),
            live_bytes=int(l),
        )
        for c, b, p, n, w, l in re.findall(
            r'Segment memory accounting: (\S+) budget_bytes=(\d+) peak_charged_bytes=(\d+) peak_contexts=(\d+) waits=(\d+) live_bytes=(\d+)',
            text,
        )
    ]
    if paired:
        require(
            len(result['sequencing_accounting']) == a.cells
            and all(x['failed'] == 0 for x in result['sequencing_accounting']),
            'Unexpected WGS fragment failures',
        )
        require(
            len(result['segment_accounting']) == a.cells
            and all(x['live_bytes'] == 0 for x in result['segment_accounting']),
            'Memory accounting leak',
        )
        target = sum(x['length'] for x in fixture['copies']) * a.coverage * a.cells
        actual = sum(x['bases'] for x in q)
        require(0.8 <= actual / target <= 1.2, 'WGS read yield outside 20% nominal target')
        result['nominal_coverage_ratio'] = actual / target
    if name == 'sdd_mixed':
        rows = [
            dict(cell=c, records=int(r), pieces=int(p), logical_bases=int(b), ignored_sites=int(i))
            for c, r, p, b, i in re.findall(
                r'SDD edit map: (\S+) records=(\d+) pieces=(\d+) logical_bases=(\d+) ignored_sites=(\d+)',
                text,
            )
        ]
        require(len(rows) == a.cells, 'Missing SDD maps')
        for x in rows:
            require(
                x['records'] == 2 * len(fixture['copies']) + 3 * len(fixture['copies']) * a.dsbs
                and x['logical_bases'] == 2 * sum(c['length'] for c in fixture['copies'])
                and x['ignored_sites'] == 0,
                'SDD fragmentation or length conservation oracle failed',
            )
        result['sdd_edit_maps'] = rows
    if name == 'mutagen':
        evaluator = legacy.load_evaluator()
        tf, counts = legacy.truth(out, a, False, evaluator)
        events = evaluator.build_truth_events(evaluator.load_truth(tf))
        result['mutation_counts'] = counts
        result['mutation_events'] = [
            dict(
                type=e['type'],
                size_bp=max(int(r['length_bp']) for r in e['rows']),
                cell_id=e['rows'][0]['cell_id'],
            )
            for e in events
        ]
        tsv(d / 'mutation_events.tsv', result['mutation_events'])
    return result


def matched_low(a, source):
    out = a.work / 'matched_low'
    out.mkdir()
    rows = []
    for i in range(a.cells):
        rng = random.Random(a.seed + 100000 + i)
        total = kept = 0
        names = [f'CELL_{i}_R{j}.fastq.gz' for j in (1, 2)]
        with (
            gzip.open(out / names[0], 'wb', compresslevel=3) as f,
            gzip.open(out / names[1], 'wb', compresslevel=3) as g,
        ):
            for r, s in zip(fastq(source / names[0]), fastq(source / names[1])):
                total += 1
                if rng.random() < a.low_coverage / a.coverage:
                    for stream, rec in ((f, r), (g, s)):
                        stream.write(b'\n'.join((rec[0], rec[1], b'+', rec[2])) + b'\n')
                    kept += 1
        require(kept > 0, 'Empty matched low-coverage sample')
        fraction = a.low_coverage / a.coverage
        require(
            abs(kept - total * fraction) <= max(5, 6 * (total * fraction * (1 - fraction)) ** 0.5),
            'Unexpected downsample yield',
        )
        rows.append(dict(cell=i, high_pairs=total, low_pairs=kept, retained_fraction=kept / total))
    for f in ('mutations.txt', 'cell_mapping.json'):
        shutil.copy2(source / f, out / f)
    return rows


def align(a, name, fq, result, ref, aligner):
    root = a.work / 'alignment' / name
    root.mkdir(parents=True)
    paired = not name.startswith('induce')
    truth = C.defaultdict(dict)
    if not paired:
        for x in result['induce']['fragments']:
            truth[x['cell']][x['read_id']] = x
    rows = []
    for r1 in sorted(fq.glob('*_R1.fastq.gz')):
        cell = r1.name.split('_R1')[0]
        sam = root / f'{cell}.sam'
        bam = root / f'{cell}.bam'
        args = [aligner, 'mem', '-t', a.threads, '-R', f'@RG\\tID:{cell}\\tSM:{cell}', ref, r1]
        if paired:
            args.append(fq / f'{cell}_R2.fastq.gz')
        if not paired and not truth[cell]:
            continue
        command(a, args, root, root / f'{cell}.align.log', stdout_file=sam, monitor_dir=root)
        with sam.open() as f:
            stat = alignment_stats(f, None if paired else truth[cell], a.end_tolerance)
        command(
            a,
            ['samtools', 'sort', '-@', max(0, a.threads - 1), '-o', bam, sam],
            root,
            root / f'{cell}.sort.log',
        )
        sam.unlink()
        command(a, ['samtools', 'index', bam], root, root / f'{cell}.index.log')
        command(a, ['samtools', 'quickcheck', '-v', bam], root, root / f'{cell}.check.log')
        cov = root / f'{cell}.coverage.tsv'
        command(
            a, ['samtools', 'coverage', bam], root, root / f'{cell}.coverage.log', stdout_file=cov
        )
        with cov.open() as f:
            stat['coverage'] = [dict(r) for r in csv.DictReader(f, delimiter='\t')]
        stat['cell'] = cell
        rows.append(stat)
        count = stat['counts']
        require(count.get('primary', 0) > 0, 'No primary alignments')
        if paired:
            expected_count = (
                sum(v['reads'] for v in result['fastq'] if v['file'].startswith(cell + '_R'))
                if 'fastq' in result
                else None
            )
            if expected_count is not None:
                require(count['primary'] == expected_count, 'WGS alignment/FASTQ count mismatch')
            require(
                count.get('mapped', 0) / count['primary'] >= a.min_mapping_fraction,
                'WGS primary mapping rate below smoke threshold',
            )
        if name == 'induce_controlled':
            require(
                count.get('exact_end', 0) == count['primary'],
                'Controlled INDUCE exact alignment failed',
            )
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--radiseq', type=Path, default=REPO / 'RadiSeq')
    p.add_argument('--data-dir', type=Path, default=REPO / 'radiSeqData')
    p.add_argument('--profile', choices=['quick', 'standard'], default='quick')
    p.add_argument('--bio', choices=['simulation', 'align', 'full'], default='simulation')
    p.add_argument('--modes', default='control,sdd,mutagen,induce')
    p.add_argument('--cells', type=int, default=2)
    p.add_argument('--coverage', type=float)
    p.add_argument('--low-coverage', type=float)
    p.add_argument('--sv-frequency', type=float, default=24)
    p.add_argument('--indel-frequency', type=float, default=20)
    p.add_argument('--dsbs', type=int, default=3, help='Isolated DSBs per chromosome copy per cell')
    p.add_argument('--scale', type=int, default=1)
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--sweep', default='', help='Comma-separated additional thread budgets')
    p.add_argument('--repeats', type=int, default=1)
    p.add_argument('--seed', type=int, default=424242)
    p.add_argument('--max-rss-gib', type=float, default=22)
    p.add_argument('--min-available-gib', type=float, default=2)
    p.add_argument('--min-free-gib', type=float, default=2)
    p.add_argument('--timeout', type=float, default=1800)
    p.add_argument('--end-tolerance', type=int, default=2)
    p.add_argument('--min-mapping-fraction', type=float, default=0.90)
    p.add_argument('--min-indel-sensitivity', type=float, default=0.05)
    p.add_argument('--min-sv-sensitivity', type=float, default=0.01)
    p.add_argument(
        '--regression',
        action='store_true',
        help='Also run existing unit and integration gates (repository executable only)',
    )
    a = p.parse_args()
    a.coverage = a.coverage if a.coverage is not None else (0.5 if a.profile == 'quick' else 10)
    a.low_coverage = a.low_coverage if a.low_coverage is not None else a.coverage / 10
    modes = set(a.modes.split(','))
    require(modes and modes <= {'control', 'sdd', 'mutagen', 'induce'}, 'Unknown mode')
    require(
        0 < a.low_coverage < a.coverage
        and a.cells >= 1
        and 1 <= a.scale <= 10
        and a.dsbs >= 1
        and a.seed > 0
        and a.repeats >= 1
        and a.threads >= 1
        and a.end_tolerance >= 0,
        'Invalid suite settings',
    )
    require(
        all(v > 0 for v in (a.timeout, a.max_rss_gib, a.min_free_gib, a.min_available_gib)),
        'Invalid limits',
    )
    budgets = list(dict.fromkeys([a.threads] + [int(s) for s in a.sweep.split(',') if s]))
    require(min(budgets) > 0, 'Invalid thread budget')
    a.radiseq = a.radiseq.resolve()
    a.data_dir = a.data_dir.resolve()
    require(
        a.radiseq.is_file() and os.access(a.radiseq, os.X_OK) and a.data_dir.is_dir(),
        'Missing RadiSeq executable/data',
    )
    a.gnu_time = shutil.which('time')
    require(a.gnu_time, 'GNU time required on PATH')
    aligner = shutil.which('bwa-mem2') or shutil.which('bwa')
    missing = []
    if a.bio != 'simulation':
        if not aligner:
            missing.append('bwa or bwa-mem2')
        if not shutil.which('samtools'):
            missing.append('samtools')
    if a.bio == 'full':
        missing.extend(t for t in ('bwa-mem2', 'bcftools', 'delly') if not shutil.which(t))
    require(not missing, 'Requested bioinformatics tools missing: ' + ', '.join(missing))
    require(a.bio != 'full' or 'mutagen' in modes, 'Full bioinformatics requires mutagen mode')
    require(a.sv_frequency > 0 and a.indel_frequency > 0, 'Mutation frequencies must be positive')
    require(
        all(
            0 <= x <= 1
            for x in (a.min_indel_sensitivity, a.min_sv_sensitivity, a.min_mapping_fraction)
        ),
        'Invalid sensitivity thresholds',
    )
    require(
        not a.regression or a.radiseq == REPO / 'RadiSeq',
        '--regression requires repository executable',
    )
    a.work = a.out.resolve()
    require(
        not any(c.isspace() for c in str(a.work) + str(a.data_dir)),
        'Use paths without whitespace (RadiSeq legacy parser)',
    )
    a.work.mkdir(parents=True, exist_ok=False)
    report = dict(
        status='RUNNING',
        bio=a.bio,
        config={k: str(v) if isinstance(v, Path) else v for k, v in vars(a).items()},
        system=dict(
            platform=platform.platform(),
            cpu_count=os.cpu_count(),
            physical_ram_bytes=psutil.virtual_memory().total,
        ),
        git_commit=legacy.git('rev-parse', 'HEAD'),
        git_status=legacy.git('status', '--porcelain'),
        executable_sha256=legacy.sha(a.radiseq),
        datasets={},
        performance=[],
        regression=[],
        checks=[],
    )

    def save():
        dump(a.work / 'report.json', report)
        tsv(a.work / 'performance.tsv', report['performance'])

    report['tool_versions'] = {}
    if a.bio != 'simulation':
        for tool, argv in [
            ('aligner', [aligner, 'version'] if 'mem2' in aligner else [aligner]),
            ('samtools', ['samtools', '--version']),
            ('bcftools', ['bcftools', '--version']),
            ('delly', ['delly', '--version']),
        ]:
            if shutil.which(argv[0]):
                v = subprocess.run(argv, text=True, capture_output=True, timeout=20)
                report['tool_versions'][tool] = (v.stdout + v.stderr).strip()[:2000]
    save()
    a.command_metrics = []
    started = time.monotonic()
    env = {**os.environ, 'RADISEQ_DATA_DIR': str(a.data_dir)}
    try:
        if a.regression:
            for target in (
                'test',
                'integration-modes',
                'integration-replay',
                'integration-induce',
                'integration-safety',
            ):
                met = command(
                    a, ['make', target], REPO, a.work / 'regression' / f'{target}.log', env
                )
                report['regression'].append(dict(target=target, status='PASS', **met))
                save()
        ref, seqs, fixture = make_inputs(a.work, a.seed, a.cells, a.dsbs, a.scale)
        report['reference_sha256'] = legacy.sha(ref)
        report['haploid_reference_bp'] = sum(map(len, seqs.values()))
        report['diploid_bp'] = sum(x['length'] for x in fixture['copies'])
        cases = [
            n
            for mode, n in [
                ('control', 'control'),
                ('sdd', 'sdd_mixed'),
                ('mutagen', 'mutagen'),
                ('induce', 'induce_controlled'),
                ('induce', 'induce_empirical'),
            ]
            if mode in modes
        ]
        for name in cases:
            baseline = None
            for threads in budgets:
                for rep in range(1, a.repeats + 1):
                    d = a.work / 'runs' / name / f't{threads}_r{rep}'
                    d.mkdir(parents=True)
                    params = settings(a, name, threads, d)
                    (d / 'parameters.txt').write_text(
                        ''.join(f'{k} = {v}\n' for k, v in params.items())
                    )
                    met = command(
                        a, [a.radiseq, 'parameters.txt'], d, d / 'radiseq.log', env, monitor_dir=d
                    )
                    out = d / 'fastq'
                    m = verify_manifest(out, report['reference_sha256'])
                    dig = digest_outputs(out)
                    met.update(
                        mode=name,
                        threads=threads,
                        repeat=rep,
                        reads=sum(m['reads_per_cell']),
                        manifest_wall_seconds=m['wall_seconds'],
                        manifest_peak_rss_native=m['peak_rss_native'],
                        manifest_peak_rss_unit=m['peak_rss_unit'],
                        output_bytes=sum(x['bytes'] for x in m['outputs']),
                    )
                    met['reads_per_second'] = met['reads'] / met['wall_seconds']
                    report['performance'].append(met)
                    if baseline is None:
                        baseline = dig
                        report['datasets'][name] = inspect_run(a, name, d, fixture, seqs, m)
                        report['datasets'][name]['path'] = str(out.relative_to(a.work))
                        report['datasets'][name]['output_sha256'] = dig
                        report['checks'].append(f'{name}: scientific and FASTQ checks passed')
                    else:
                        require(
                            dig == baseline,
                            f'{name}: deterministic output mismatch at {threads} threads repeat {rep}',
                        )
                    save()
            report['checks'].append(
                f'{name}: {len(budgets) * a.repeats} run(s), identical FASTQ/CSV/mutation JSON digests'
            )
            save()
        if 'mutagen' in report['datasets']:
            source = a.work / report['datasets']['mutagen']['path']
            report['matched_low'] = matched_low(a, source)
            tsv(a.work / 'matched_low.tsv', report['matched_low'])
        if a.bio != 'simulation':
            command(a, [aligner, 'index', ref], a.work, a.work / 'index.log', monitor_dir=a.work)
            for name, data in report['datasets'].items():
                data['alignment'] = align(a, name, a.work / data['path'], data, ref, aligner)
                save()
            if 'mutagen' in report['datasets']:
                low_q = [
                    scan_fastq(f, 150) for f in sorted((a.work / 'matched_low').glob('*.fastq.gz'))
                ]
                report['matched_low_fastq'] = low_q
                report['matched_low_alignment'] = align(
                    a, 'mutagen_low', a.work / 'matched_low', {'fastq': low_q}, ref, aligner
                )
        if a.bio == 'full' and 'mutagen' in report['datasets']:
            legacy.run = lambda argv, cwd, log, env=None: command(
                a, argv, cwd, log, env, monitor_dir=a.work
            )
            for name, fq in [
                ('mutated_high', a.work / report['datasets']['mutagen']['path']),
                ('matched_low', a.work / 'matched_low'),
            ]:
                dest = {}
                report.setdefault('variant_calling', {})[name] = dest
                legacy.bio(a.work, name, fq, fq / 'mutations.txt', a, dest)
                save()
            if 'control' in report['datasets']:
                fq = a.work / report['datasets']['control']['path']
                tf, _ = legacy.truth(fq, a, True, legacy.load_evaluator())
                dest = {}
                report['variant_calling']['negative_control'] = dest
                legacy.bio(a.work, 'negative_control', fq, tf, a, dest)
                save()
        report['status'] = {
            'simulation': 'SIMULATION_ONLY_PASS',
            'align': 'ALIGNMENT_PASS',
            'full': 'FULL_PASS',
        }[a.bio]
    except BaseException as e:
        report['status'] = 'FAIL'
        report['error'] = str(e)
        raise
    finally:
        report['elapsed_seconds'] = time.monotonic() - started
        save()
        try:
            from plot_suite import render

            render(a.work, report)
        except Exception as e:
            report['report_error'] = str(e)
            report['status'] = 'FAIL'
            save()
            print('Plot/report error:', e, file=sys.stderr)
            if sys.exc_info()[0] is not None and 'error' not in report:
                raise
    print('Report:', a.work / 'REPORT.md', flush=True)


if __name__ == '__main__':
    main()
