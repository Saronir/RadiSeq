#!/usr/bin/env python3
"""Positive INDUCE-seq regression, independent coordinate oracle and upstream comparison."""

import argparse, csv, gzip, hashlib, json, os, random, re, subprocess, tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent


def inputs(w, scale=1, cells=3):
    lengths = [10000 * scale, 12000 * scale, 14000 * scale]
    rng = random.Random(493)
    seqs = [''.join(rng.choices('ACGT', k=n)) for n in lengths]
    with (w / 'ref.fa').open('w') as f:
        for i, seq in enumerate(seqs):
            f.write(
                f'>chr{i + 1}\n' + '\n'.join(seq[j : j + 80] for j in range(0, len(seq), 80)) + '\n'
            )
    header = (HERE / 'zero_damage.sdd').read_text()
    header = re.sub(
        r'^Chromosome sizes,.*$',
        f'Chromosome sizes, 3, ' + ', '.join(f'{n / 1e6:.6f}' for n in lengths) + ';',
        header,
        flags=re.M,
    )
    header = re.sub(r'^Dose or fluence,.*$', 'Dose or fluence, 1.0;', header, flags=re.M)
    rows = []
    expected = []
    for c in range(cells):
        records = [
            (1, 1000 + c * 10, '1,1,1/4,3,1'),
            (1, 3000 + c * 10, '1,1,1/4,1,1'),
            (2, 1200 + c * 10, '1,1,1/4,1,1'),
            (3, 2000 + c * 10, '1,1,1/4,1,1'),
        ]
        expected.append(
            [
                (1002 + c * 10, 1001 + c * 10, 0),
                (3000 + c * 10, 3001 + c * 10, 0),
                (1200 + c * 10, 1201 + c * 10, 1),
                (2000 + c * 10, 2001 + c * 10, 2),
            ]
        )
        for j, (chr, pos, damage) in enumerate(records):
            rows.append(f'{2 if j == 0 else 0},0;\t1,0;\t1,{chr},1,0;\t{pos};\tx;\tz;\t{damage};\n')
    (w / 'damage.sdd').write_text(header + ''.join(rows))
    (w / 'fragments.txt').write_text('109 0\n110 1\n111 0\n')
    (w / 'retain.csv').write_text('bp,probability\n1,1\n1000,1\n')
    (w / 'quality.txt').write_text(
        ''.join(f'.\t{i}\t79\t\n.\t{i}\t10000000\t\n' for i in range(150))
    )
    return seqs, expected


def run(
    w,
    name,
    exe,
    data,
    cells=3,
    threads=4,
    old=False,
    expect_error=False,
    prepare_only=False,
    **extra,
):
    d = w / name
    d.mkdir()
    p = {
        'sddFilePath': '../damage.sdd',
        'reference_genome_FASTAfile': '../ref.fa',
        'induce_seq': 'True',
        'number_of_threads': threads,
        'number_of_cells_in_sample': cells,
        'number_of_cells_to_sequence': cells,
        'random_seed': 424242,
        'illumina_sequencer': 'Custom',
        'custom_read1_quality_profile_path': '../quality.txt',
        'custom_read2_quality_profile_path': '../quality.txt',
        'read_length': 20,
        'do_paired_end_sequencing': 'False',
        'output_directory_path': './output',
        'output_FASTQ_filename_prefix': 'CELL',
        'read1_insertion_error_rate': 0,
        'read1_deletion_error_rate': 0,
        'make_summary_report': 'True',
        'compress_output': 'True',
        'generate_reads': 'True',
        'DSB_threshold_in_bp': 10,
        'dsb_end_fragment_size_distribution_path': '../fragments.txt',
        'probability_of_sequencing_path': '../retain.csv',
        'probability_of_sequencing_multiplier': 1,
        'P5_adapter_length': 10,
        'remove_strands_with_SSBs': 'False',
        'output_dsbs': 'True',
        'output_sequenced_dsbs': 'True',
    }
    if not old:
        p.update(
            total_thread_budget=threads,
            gzip_compression_level=6,
            number_of_cells_to_mutate=0,
            input_mutations_path='none',
        )
    p.update(extra)
    (d / 'parameters.txt').write_text(''.join(f'{k} = {v}\n' for k, v in p.items()))
    if prepare_only:
        return d
    env = {
        **os.environ,
        'RADISEQ_DATA_DIR': str(data),
        'OMP_NUM_THREADS': str(threads),
        'OMP_THREAD_LIMIT': str(threads),
    }
    with (d / 'run.log').open('w') as f:
        r = subprocess.run(
            [str(exe), 'parameters.txt'],
            cwd=d,
            env=env,
            stdout=f,
            stderr=subprocess.STDOUT,
            timeout=120,
        )
    if expect_error:
        assert r.returncode != 0, (name, 'unexpected pass')
        return d
    assert r.returncode == 0, (name, (d / 'run.log').read_text()[-2500:])
    return d


def csvrows(path):
    with path.open() as f:
        return [tuple(map(int, row)) for row in list(csv.reader(f))[1:]]


def end_rows(d, cell):
    return csvrows(d / 'output' / f'CELL_{cell}_dsb_blunted_ends.csv')


def fragments(d, cell):
    return csvrows(d / 'output' / f'CELL_{cell}_sequenced_dsbs.csv')


def fastq(d, cell, compressed=True):
    p = d / 'output' / f'CELL_{cell}_R1.fastq{".gz" if compressed else ""}'
    with gzip.open(p, 'rt') if compressed else p.open() as f:
        lines = f.read().splitlines()
    assert len(lines) % 4 == 0
    return [tuple(lines[i : i + 4]) for i in range(0, len(lines), 4)]


def digest(d):
    return {
        p.name: hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted((d / 'output').glob('CELL*'))
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--candidate', type=Path, default=REPO / 'RadiSeq')
    ap.add_argument('--candidate-data', type=Path, default=REPO / 'radiSeqData')
    ap.add_argument('--upstream', type=Path)
    ap.add_argument('--upstream-data', type=Path)
    ap.add_argument('--out', type=Path)
    args = ap.parse_args()
    exe = args.candidate.resolve()
    data = args.candidate_data.resolve()
    old = args.upstream.resolve() if args.upstream else None
    old_data = args.upstream_data.resolve() if args.upstream_data else None
    temp = None
    if args.out:
        w = args.out.resolve()
        w.mkdir()
    else:
        temp = tempfile.TemporaryDirectory(prefix='radiseq-induce-')
        w = Path(temp.name)
    seqs, expected = inputs(w)
    offsets = [0, len(seqs[0]), len(seqs[0]) + len(seqs[1])]
    a = run(w, 'budget1', exe, data, threads=1)
    for n in (2, 4, 8):
        b = run(w, f'budget{n}', exe, data, threads=n)
        assert digest(b) == digest(a), f'Scheduling mismatch {n}'
    print('PASS native thread-budget invariance (1, 2, 4, 8), byte-identical FASTQ/CSV')
    # independent genome and fragment coordinates; all chosen DSBs have 100bp fragments.
    for cell, row in enumerate(expected, 1):
        assert [(r[2], r[3], r[4]) for r in end_rows(a, cell)] == row
        fs = fragments(a, cell)
        assert len(fs) == 8
        fq = fastq(a, cell)
        assert len(fq) == 8
        for f, rec in zip(fs, fq):
            _, _, lo, hi, chr, forward, i = f
            assert abs(lo - hi) + 1 == 100
            assert rec[0].endswith('_read' + str(i))
            assert rec[2] == '+'
            assert len(rec[1]) == len(rec[3]) == 20
            if forward:
                want = seqs[chr][lo - 1 : lo + 19]
            else:
                want = seqs[chr][lo - 20 : lo][::-1].translate(str.maketrans('ACGT', 'TGCA'))
            assert rec[1] == want, (cell, f, rec[1], want)
            assert set(rec[3]) == {'p'}, rec[3]
    print(
        'PASS independently expected DSB clusters, blunted ends, fragment size, oriented reference sequence, Phred+33 across 3 chromosomes'
    )
    if old:
        u = run(w, 'upstream', old, old_data, threads=1, old=True)
        for c in range(1, 4):
            assert end_rows(u, c) == end_rows(a, c), (c, end_rows(u, c), end_rows(a, c))
            assert [(f[0], f[2], f[4], f[5], f[6]) for f in fragments(u, c)] == [
                (f[0], f[2], f[4], f[5], f[6]) for f in fragments(a, c)
            ]
            # Upstream CDF overwrites cumulative-probability ties with zero-weight bins.
            assert all(abs(f[2] - f[3]) + 1 == 101 for f in fragments(u, c))
        print(
            'PASS exact upstream blunted-end, capture count, strand and start parity; corrected upstream zero-weight CDF tie (101 vs configured 100 bp)'
        )
        # Upstream read offsets for later chromosomes omit FASTA newline bytes, and its quality offset is +32.
        for c in range(1, 4):
            x, y = fastq(u, c), fastq(a, c)
            assert len(x) == len(y) == 8
            for f, xr, yr in zip(fragments(a, c), x, y):
                if f[4] == 0:
                    assert xr[1] == yr[1], (xr, yr)
        print(
            'PASS exact upstream sequence parity on chromosome 1; later chromosome reads validated against independent reference instead'
        )
    b = run(
        w,
        'no_reads',
        exe,
        data,
        generate_reads='False',
        reference_genome_FASTAfile='../not_present.fa',
        illumina_sequencer='Unused',
        threads=4,
    )
    assert not list((b / 'output').glob('*.fastq*'))
    assert all(fragments(a, c) == fragments(b, c) for c in range(1, 4))
    print('PASS coordinate-only without FASTA/read profiles')
    b = run(w, 'uncompressed', exe, data, compress_output='False')
    assert all(fastq(a, c) == fastq(b, c, False) for c in range(1, 4))
    print('PASS plain vs compressed FASTQ')
    b = run(w, 'cache_build', exe, data, induce_seq_genome_fasta_path='../cache.fa')
    b2 = run(
        w,
        'cache_reuse',
        exe,
        data,
        induce_seq_genome_fasta_path='../cache.fa',
        reference_genome_FASTAfile='../nonexistent.fa',
    )
    assert digest(b) == digest(a) == digest(b2)
    print('PASS cache build/reuse without reference input')
    (w / 'overlay.txt').write_text('probability_of_sequencing_multiplier = 0\n')
    b = run(w, 'overlay', exe, data, induce_seq_parameters_path='../overlay.txt')
    assert all(
        not fastq(b, c) and not fragments(b, c) and len(end_rows(b, c)) == 4 for c in range(1, 4)
    )
    print('PASS main/INDUCE custom overlay precedence and empty gzip')
    # Short fragments force adapter read-through; setting all retention forces both ends.
    (w / 'short.txt').write_text('15 0\n16 1\n17 0\n')
    b = run(
        w,
        'short',
        exe,
        data,
        dsb_end_fragment_size_distribution_path='../short.txt',
        P7_adapter_sequence='ACGIII',
    )
    for c in range(1, 4):
        for f, record in zip(fragments(b, c), fastq(b, c)):
            assert len(record[1]) == len(record[3]) == 12 and record[1][6:9] == 'ACG'
    print('PASS short fragment P7 read-through, variable read lengths and quality lengths')
    for name, kwargs in [
        ('invalid_keep', {'probability_of_sequencing_multiplier': 1.5}),
        ('mixed_mode', {'structural_variation_frequency': 1}),
        ('missing_overlay', {'induce_seq_parameters_path': '../notthere.txt'}),
    ]:
        run(w, name, exe, data, expect_error=True, **kwargs)
    print('PASS invalid parameters and incompatible mutation mode rejected')
    # Pure isolated SSBs, terminal cuts and damage on adjacent chromosome ends must not form DSBs.
    text = (w / 'damage.sdd').read_text().split('***EndOfHeader***;')[0] + '***EndOfHeader***;\n'
    (w / 'damage.sdd').write_text(
        text
        + '2,0;\t1,0;\t1,1,1,0;\t9999;\tx;\tz;\t1,1,1;\n0,0;\t1,0;\t1,2,1,0;\t1;\tx;\tz;\t4,1,1;\n0,0;\t1,0;\t1,3,1,0;\t14000;\tx;\tz;\t1,1,1/4,1,1;\n'
    )
    b = run(w, 'boundary', exe, data, cells=1, threads=4)
    assert not end_rows(b, 1) and not fastq(b, 1)
    print('PASS chromosome boundary and terminal-break safeguards')
    # Positive DSB containing left-strand SSB inside left fragment; base lesion on right.
    (w / 'damage.sdd').write_text(
        text
        + '2,0;\t1,0;\t1,1,1,0;\t950;\tx;\tz;\t1,1,1;\n0,0;\t1,0;\t1,1,1,0;\t1000;\tx;\tz;\t1,1,1/4,1,1;\n0,0;\t1,0;\t1,1,1,0;\t1005;\tx;\tz;\t3,1,1;\n'
    )
    b = run(w, 'ssb', exe, data, cells=1, remove_strands_with_SSBs='True')
    fs = fragments(b, 1)
    assert len(fs) == 1 and fs[0][5] == 1
    assert fastq(b, 1)[0][1][4] == 'N'
    print('PASS SSB-specific fragment removal and strand-specific base masking')
    # Two closely spaced clusters: internal fragments with two adapters are dropped.
    (w / 'damage.sdd').write_text(
        text
        + ''.join(
            f'{2 if j == 0 else 0},0;\t1,0;\t1,1,1,0;\t{pos};\tx;\tz;\t1,1,1/4,1,1;\n'
            for j, pos in enumerate((1000, 1040, 3000))
        )
    )
    b = run(w, 'overlap', exe, data, cells=1)
    assert len(end_rows(b, 1)) == 3
    assert len(fragments(b, 1)) == 4
    print('PASS nearby DSB fragment overlap/dual-adapter rejection')
    # Run distributed lengths, empirical length-dependent retention, real quality and indel model.
    (w / 'damage.sdd').write_text(
        text
        + ''.join(
            f'{2 if j == 0 else 0},0;\t1,0;\t1,1,1,0;\t{pos};\tx;\tz;\t1,1,1/4,1,1;\n'
            for j, pos in enumerate(range(1000, 9600, 400))
        )
    )
    b = run(
        w,
        'empirical',
        exe,
        data,
        cells=1,
        read_length=100,
        illumina_sequencer='HiSeqX',
        dsb_end_fragment_size_distribution_path='default',
        probability_of_sequencing_path='default',
        P5_adapter_length=58,
        read1_insertion_error_rate=0.001,
        read1_deletion_error_rate=0.001,
    )
    f = fragments(b, 1)
    q = fastq(b, 1)
    assert len(end_rows(b, 1)) == 22 and 0 < len(f) == len(q) <= 44
    assert all(
        0 < len(r[1]) == len(r[3]) <= 100
        and set(r[1]) <= set('ACGTN')
        and all(33 <= ord(x) <= 126 for x in r[3])
        for r in q
    )
    print(
        'PASS empirical fragment/retention distributions, built-in HiSeqX quality, nonzero read indel rates'
    )
    (w / 'bad-cache.fa').write_text('>chr1 10000\nACGT\n')
    run(
        w,
        'invalid_cache',
        exe,
        data,
        cells=1,
        expect_error=True,
        induce_seq_genome_fasta_path='../bad-cache.fa',
    )
    print('PASS malformed cached reference rejected')
    # Opposite strand cuts from separately simulated particles merge into DSBs.
    (w / 'damage.sdd').write_text(text + '2,0;\t1,0;\t1,1,1,0;\t1000;\tx;\tz;\t1,1,1;\n')
    (w / 'second.sdd').write_text(text + '2,0;\t1,0;\t1,1,1,0;\t1000;\tx;\tz;\t4,1,1;\n')
    settings = dict(
        merge_damages_from_multiple_particles='True',
        number_of_particles_to_merge=2,
        primary_particles_simulated='first,second',
        sddFilePath='../damage.sdd,../second.sdd',
    )
    b = run(w, 'merged', exe, data, cells=1, **settings)
    assert len(end_rows(b, 1)) == 1 and len(fastq(b, 1)) == 2
    b2 = run(w, 'merged-inline', exe, data, cells=1, threads=1, **settings)
    assert digest(b) == digest(b2)
    # Expected zero dose for the second source, actual dose one: all its cuts are removed.
    (w / 'second.sdd').write_text(
        re.sub(
            r'^Dose or fluence,.*$',
            'Dose or fluence, 0;',
            (w / 'second.sdd').read_text(),
            flags=re.M,
        )
    )
    (w / 'dose1.txt').write_text('1\n')
    (w / 'dose2.txt').write_text('1\n')
    b = run(
        w,
        'dose',
        exe,
        data,
        cells=1,
        **settings,
        adjust_damages_with_actual_dose='True',
        actual_dose_delivered_data='../dose1.txt,../dose2.txt',
    )
    assert not end_rows(b, 1) and not fastq(b, 1)
    print('PASS merged opposite-strand particle damage, deterministic seed, actual-dose removal')
    # Both diploid SDD chromosome-order conventions, including the final sex chromosome.
    seqs.append(''.join(random.Random(918).choices('ACGT', k=15000)))
    with (w / 'ref.fa').open('w') as f:
        for i, seq in enumerate(seqs):
            f.write(f'>chr{i + 1}\n' + seq + '\n')
    for mode, layout in [(1, [0, 0, 1, 1, 2, 3]), (2, [0, 1, 0, 1, 2, 3])]:
        header = re.sub(
            r'^Chromosome sizes,.*$',
            'Chromosome sizes, 6, ' + ', '.join(f'{len(seqs[i]) / 1e6:.6f}' for i in layout) + ';',
            text,
            flags=re.M,
        )
        (w / 'damage.sdd').write_text(
            header
            + ''.join(
                f'{2 if j == 0 else 0},0;\t1,0;\t1,{j + 1},1,0;\t1000;\tx;\tz;\t1,1,1/4,1,1;\n'
                for j in range(6)
            )
        )
        b = run(w, f'diploid-{mode}', exe, data, cells=1)
        assert len(end_rows(b, 1)) == 6 and len(fragments(b, 1)) == 12
        for f, r in zip(fragments(b, 1), fastq(b, 1)):
            seq = seqs[layout[f[4]]]
            pos = f[2]
            want = (
                seq[pos - 1 : pos + 19]
                if f[5]
                else seq[pos - 20 : pos][::-1].translate(str.maketrans('ACGT', 'TGCA'))
            )
            assert r[1] == want, (mode, f, r[1], want)
    print('PASS both diploid chromosome copy-order conventions, independent sequence oracle')
    print('INDUCE_SEQ_PASS')


if __name__ == '__main__':
    main()
