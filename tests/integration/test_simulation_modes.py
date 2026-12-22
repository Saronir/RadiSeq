#!/usr/bin/env python3
"""Exercise explicit mode dispatch, SDD-free layouts and legacy compatibility."""

import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
from types import SimpleNamespace
import run as integration
import test_induce_seq as induce
from test_sdd_compat import damage_fixture


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--radiseq', type=Path, default=integration.REPO / 'RadiSeq')
    p.add_argument('--data-dir', type=Path, default=integration.REPO / 'radiSeqData')
    args = p.parse_args()
    exe = args.radiseq.resolve()
    data = args.data_dir.resolve()
    env = {**os.environ, 'RADISEQ_DATA_DIR': str(data)}
    with tempfile.TemporaryDirectory(prefix='radiseq-modes-') as tmp:
        work = Path(tmp)
        integration.reference(work, 424242)
        header = (work / 'zero_damage.sdd').read_text()

        def simulate(name, changes=None, mutagen=False, cells=1, error=None, existing_temp=False):
            dest = work / name
            dest.mkdir()
            config = SimpleNamespace(
                threads=2,
                cells=cells,
                seed=424242,
                coverage=0.02,
                indel_frequency=20,
                sv_frequency=5,
            )
            integration.params(work, dest, config, not mutagen)
            param = dest / 'parameters.txt'
            text = param.read_text()
            for key, val in (changes or {}).items():
                text, n = re.subn(
                    r'^\s*' + re.escape(key) + r'\s*=.*$', f'{key} = {val}', text, flags=re.M
                )
                if not n:
                    text += f'\n{key} = {val}\n'
            param.write_text(text)
            if existing_temp:
                (dest / 'fastq' / 'temp').mkdir(parents=True)
                (dest / 'fastq' / 'temp' / 'keep.txt').write_text('do not delete')
            result = subprocess.run(
                [str(exe), 'parameters.txt'],
                cwd=dest,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=180,
            )
            (dest / 'run.log').write_text(result.stdout)
            if error:
                assert result.returncode != 0 and error in result.stdout, (
                    name,
                    result.stdout[-3000:],
                )
                assert not list((dest / 'fastq').glob('*.fastq*')), name
                if existing_temp:
                    assert (dest / 'fastq' / 'temp' / 'keep.txt').read_text() == 'do not delete'
                return
            assert result.returncode == 0, (name, result.stdout[-3000:])
            out = dest / 'fastq'
            summary = (out / 'Run_summary_report.txt').read_text()
            assert 'Sequencing protocol: WGS' in summary
            ids = list(
                map(
                    int,
                    re.search(r'Selected biological cell IDs \(output order\):([^\n]*)', summary)[
                        1
                    ].split(),
                )
            )
            assert len(ids) == len(set(ids)), ids
            assert len(ids) == int(
                re.search(
                    r'Number of cells randomly sampled from the sample pool for sequencing\s*:\s*(\d+)',
                    summary,
                )[1]
            )
            return out, summary, result.stdout, ids

        def digest(out):
            return {f.name: integration.sha(f) for f in sorted(out.glob('*.fastq.gz'))}

        base = {
            'sequencing_protocol': 'WGS',
            'enable_sdd_damage': 'False',
            'enable_mutagen': 'False',
            'sddFilePath': 'none',
            'genome_ploidy': 'diploid',
            'unpaired_chromosomes': 2,
            'chromosome_order': 'paired',
            'adjust_damages_with_actual_dose': 'False',
            'number_chromo': 0,
        }
        a = simulate('legacy_control')
        b = simulate('explicit_control', base)
        assert (
            digest(a[0]) == digest(b[0])
            and 'Genome layout source: FASTA' in b[1]
            and 'Chromosome copies: 46' in b[1]
        )
        assert 'SDD damage enabled: false' in a[1] and 'MutaGen enabled: false' in b[1]
        print(
            'PASS SDD-free diploid XY control, byte-identical FASTQ to legacy dummy SDD', flush=True
        )
        a = simulate('legacy_bulk', {'single_or_bulk_sequencing': 'Bulk'})
        b = simulate('explicit_bulk', {**base, 'single_or_bulk_sequencing': 'Bulk'})
        assert digest(a[0]) == digest(b[0])
        print('PASS standalone bulk WGS matches legacy dummy SDD', flush=True)
        simulate(
            'existing_temp',
            base,
            error='Cannot create run-owned temporary directory',
            existing_temp=True,
        )
        print('PASS existing temp directory and sentinel protected', flush=True)
        m = {**base, 'enable_mutagen': 'True'}
        a = simulate('legacy_mutagen', mutagen=True)
        b = simulate('explicit_mutagen', m, mutagen=True)
        meta = 'Mutated_cell_1_mutations.json'
        assert json.loads((a[0] / meta).read_text()) == json.loads((b[0] / meta).read_text())
        assert digest(a[0]) == digest(b[0]) and 'MutaGen enabled: true' in b[1]
        c = simulate(
            'explicit_replay',
            {
                **m,
                'input_mutations_path': b[0] / meta,
                'indel_frequency': 0,
                'structural_variation_frequency': 0,
            },
            mutagen=True,
        )
        assert digest(c[0]) == digest(b[0])
        print('PASS standalone MutaGen generation and replay, identical to legacy', flush=True)
        # Both diploid orderings; a legacy grouped header must yield the same FASTQ.
        lengths = list(integration.LENGTHS.values())
        copies = lengths[:-2] * 2 + lengths[-2:]
        (work / 'zero_damage.sdd').write_text(
            re.sub(
                r'^Chromosome sizes,.*$',
                'Chromosome sizes, 46, ' + ', '.join(f'{n / 1e6:.6f}' for n in copies) + ';',
                header,
                flags=re.M,
            )
        )
        a = simulate('legacy_grouped')
        b = simulate('explicit_grouped', {**base, 'chromosome_order': 'grouped'})
        assert digest(a[0]) == digest(b[0]) and 'diploid grouped' in b[1]
        print('PASS explicit grouped XY layout matches legacy grouped layout', flush=True)
        # Generic haploid and fully paired diploid layout, including the single-record case.
        (work / 'tiny.fa').write_text(
            '>chromosomeA\n' + ('ACGT' * 5000) + '\n>chromosomeB\n' + ('TGCA' * 6000) + '\n'
        )
        (work / 'single.fa').write_text('>chromosomeA\n' + ('ACGT' * 5000) + '\n')
        for name, ploidy, order, unpaired, count, ref in [
            ('haploid', 'haploid', 'paired', 0, 2, 'tiny.fa'),
            ('paired', 'diploid', 'paired', 0, 4, 'tiny.fa'),
            ('grouped', 'diploid', 'grouped', 0, 4, 'tiny.fa'),
            ('one', 'haploid', 'paired', 0, 1, 'single.fa'),
        ]:
            out, summary, _, _ = simulate(
                name,
                {
                    **base,
                    'genome_ploidy': ploidy,
                    'chromosome_order': order,
                    'unpaired_chromosomes': unpaired,
                    'reference_genome_FASTAfile': '../' + ref,
                    'number_chromo': count,
                    'total_read_coverage': 2,
                },
            )
            assert f'Chromosome copies: {count}\n' in summary and digest(out)
        print(
            'PASS haploid, generic fully paired and grouped diploid, single chromosome', flush=True
        )
        # Population sampling must not misclassify exposures beyond requested sample size.
        (work / 'zero_damage.sdd').write_text(damage_fixture(header, 6))
        a = simulate(
            'sdd_sample',
            {
                'sequencing_protocol': 'WGS',
                'enable_sdd_damage': 'True',
                'enable_mutagen': 'False',
                'number_of_cells_in_sample': 6,
                'number_of_cells_to_sequence': 3,
            },
            cells=3,
        )
        assert 'SDD damage enabled: true' in a[1] and a[2].count('SDD edit map: Damaged_cell_') == 3
        assert all(f'SDD edit map: Damaged_cell_{i}.fa' in a[2] for i in a[3])
        assert 'Undamaged_cell.fa requested=' not in a[2]
        b = simulate(
            'mixed_population',
            {**base, 'number_of_cells_in_sample': 6, 'number_of_cells_to_sequence': 6},
            cells=6,
        )
        assert set(b[3]) == set(range(1, 7))
        print(
            'PASS distinct biological cell IDs, full SDD population sampled, only selected damage built',
            flush=True,
        )
        # Explicit INDUCE-seq must retain legacy numerical outputs.
        iw = work / 'induce'
        iw.mkdir()
        induce.inputs(iw)
        a = induce.run(iw, 'legacy', exe, data)
        b = induce.run(
            iw,
            'explicit',
            exe,
            data,
            prepare_only=True,
            sequencing_protocol='INDUCE',
            enable_sdd_damage='True',
            enable_mutagen='False',
        )
        param = b / 'parameters.txt'
        param.write_text(re.sub(r'^induce_seq\s*=.*\n', '', param.read_text(), flags=re.M))
        proc = subprocess.run(
            [str(exe), 'parameters.txt'],
            cwd=b,
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=120,
        )
        assert proc.returncode == 0, proc.stdout[-3000:]
        assert induce.digest(a) == induce.digest(b)
        assert 'SDD damage enabled: true' in (b / 'output' / 'Run_summary_report.txt').read_text()
        c = induce.run(
            iw,
            'truth_only',
            exe,
            data,
            sequencing_protocol='INDUCE',
            enable_sdd_damage='True',
            enable_mutagen='False',
            generate_reads='False',
            reference_genome_FASTAfile='../missing.fa',
        )
        assert not list((c / 'output').glob('*.fastq*')) and list((c / 'output').glob('*dsbs.csv'))
        print(
            'PASS explicit INDUCE-seq matches legacy; coordinate-only works without FASTA',
            flush=True,
        )
        # Invalid/ambiguous mode combinations are rejected before FASTQ emission.
        cases = [
            (
                'protocol_conflict',
                {'sequencing_protocol': 'INDUCE', 'induce_seq': 'False'},
                False,
                'Conflicting sequencing_protocol',
            ),
            (
                'missing_sdd',
                {**base, 'enable_sdd_damage': 'True'},
                False,
                'SDD damage requires sddFilePath',
            ),
            (
                'disabled_sdd',
                {**base, 'sddFilePath': '../zero_damage.sdd'},
                False,
                'enable_sdd_damage=False',
            ),
            ('disabled_mutagen', {**base, 'indel_frequency': 1}, False, 'enable_mutagen=False'),
            ('missing_rates', m, False, 'requires positive mutation frequency'),
            (
                'combined',
                {'enable_sdd_damage': 'True', 'enable_mutagen': 'True'},
                True,
                'Combined SDD damage and MutaGen',
            ),
            ('legacy_combined', {}, True, 'Combined SDD damage and MutaGen'),
            (
                'induce_no_sdd',
                {**base, 'sequencing_protocol': 'INDUCE', 'induce_seq': 'True'},
                False,
                'INDUCE-seq requires SDD damage',
            ),
            ('wgs_no_reads', {**base, 'generate_reads': 'False'}, False, 'generate_reads=False'),
            (
                'ambiguous_layout',
                {'genome_ploidy': 'diploid'},
                False,
                'Genome layout is taken from SDD',
            ),
            (
                'wrong_count',
                {**base, 'number_chromo': 45},
                False,
                'number_chromo does not match FASTA',
            ),
            ('bad_layout', {**base, 'unpaired_chromosomes': 24}, False, 'Diploid FASTA requires'),
            ('missing_layout', {'sddFilePath': 'none'}, False, 'specify genome_ploidy'),
            (
                'invalid_protocol',
                {'sequencing_protocol': 'RNA'},
                False,
                'sequencing_protocol must be',
            ),
            (
                'disabled_dose',
                {**base, 'adjust_damages_with_actual_dose': 'True'},
                False,
                'SDD merge/dose adjustment requires',
            ),
            (
                'replay_and_generate',
                {**m, 'input_mutations_path': '../unread.json'},
                True,
                'requires zero mutation-generation frequencies',
            ),
        ]
        for name, changes, mutagen, error in cases:
            simulate(name, changes, mutagen, error=error)
        # A 5% genome-size discrepancy used to truncate to zero; reject at 1%.
        mismatch = [
            round(n * 1.05) for n in [n for n in lengths[:-2] for _ in range(2)] + lengths[-2:]
        ]
        (work / 'zero_damage.sdd').write_text(
            re.sub(
                r'^Chromosome sizes,.*$',
                'Chromosome sizes, 46, ' + ', '.join(f'{n / 1e6:.6f}' for n in mismatch) + ';',
                header,
                flags=re.M,
            )
        )
        simulate(
            'tolerance',
            {'acceptable_difference_in_seq_length_percent': 1},
            error='significantly different',
        )
        print(
            f'PASS {len(cases)} incompatible configurations and fractional genome-length tolerance rejected',
            flush=True,
        )
        print('SIMULATION_MODES_PASS', flush=True)


if __name__ == '__main__':
    main()
