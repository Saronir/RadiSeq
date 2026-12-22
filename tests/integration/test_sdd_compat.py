#!/usr/bin/env python3
"""SDD edit map parity vs old engine where valid; corrected break oracle separately."""

import argparse
import collections
from pathlib import Path
import re
import tempfile
from types import SimpleNamespace
import subprocess
import os
import run as integration
from benchmark_edit_maps import measure, replace_params, output_digest


def damage_fixture(header, cells, kind='base', dose=None):
    if dose is not None:
        header = re.sub(r'^Dose or fluence,.*$', f'Dose or fluence, {dose};', header, flags=re.M)
    records = []
    # First chromosome: baseline global-coordinate mapping agrees exactly
    # with per-chromosome mapping; other chromosomes tested by oracle.
    for i in range(cells):
        coord = 10000 + i * 300
        hits = '2,2,1/3,3,1' if kind == 'base' else '1,1,1/2,2,1/3,3,1/4,5,1'
        records.append(f'2,0;\t1,0;\t1,1,1,0;\t{coord};\tx;\tz;\t{hits};\n')
    return header.replace(
        'Damage and primary count, 0, 0;',
        f'Damage and primary count, {cells * (2 if kind == "base" else 4)}, {cells};',
    ) + ''.join(records)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline', required=True, type=Path)
    p.add_argument('--baseline-data', required=True, type=Path)
    p.add_argument('--candidate', type=Path, default=integration.REPO / 'RadiSeq')
    p.add_argument('--data-dir', type=Path, default=integration.REPO / 'radiSeqData')
    a = p.parse_args()
    with tempfile.TemporaryDirectory(prefix='radiseq-sdd-') as tmp:
        work = Path(tmp)
        integration.reference(work, 424242)
        sdd = work / 'zero_damage.sdd'
        header = sdd.read_text()

        def case(name, exe, data, changes=None):
            dest = work / name
            dest.mkdir()
            integration.params(work, dest, conf, True)
            if changes:
                replace_params(dest, changes)
            metrics = measure(exe.resolve(), data.resolve(), dest)
            log = (dest / 'run.log').read_text()
            assert (
                f'Built damage genomes of {conf.cells} cells' in log
                and 'Damaged_cell_1.fa requested=' in log
            ), log[-3000:]
            map_stats = re.findall(
                r'SDD edit map: .*?records=(\d+) pieces=(\d+) logical_bases=(\d+) ignored_sites=(\d+)',
                log,
            )
            if map_stats:
                bases = 2 * (
                    2 * sum(integration.LENGTHS.values())
                    - integration.LENGTHS['chrX']
                    - integration.LENGTHS['chrY']
                )
                assert len(map_stats) == conf.cells and all(
                    int(b) == bases and int(i) == 0 for _, _, b, i in map_stats
                )
            return output_digest(dest), metrics, map_stats

        for mode, paired, gc, mda in [
            ('Single', 'True', 0, 'Uniform'),
            ('Single', 'False', 0.01, 'MDA'),
            ('Bulk', 'True', 0.01, 'Uniform'),
            ('Bulk', 'False', 0, 'Uniform'),
        ]:
            conf = SimpleNamespace(
                threads=4, cells=3, seed=424242, coverage=0.25, indel_frequency=0, sv_frequency=0
            )
            sdd.write_text(damage_fixture(header, conf.cells))
            tag = f'{mode}_{paired}'
            settings = {
                'single_or_bulk_sequencing': mode,
                'do_paired_end_sequencing': paired,
                'degree_of_GC_bias': gc,
                'coverage_distribution': mda,
            }
            expected, _, _ = case(tag + '_legacy', a.baseline, a.baseline_data, settings)
            for budget in [1, 4, 8]:
                got, m, stats = case(
                    tag + f'_new_{budget}',
                    a.candidate,
                    a.data_dir,
                    {**settings, 'total_thread_budget': budget},
                )
                assert got == expected, (tag, budget)
                assert m['sampled_peak_native_threads'] <= budget
                assert all(int(r) == 92 for r, _, _, _ in stats)
            got, _, _ = case(
                tag + '_fasta', a.candidate, a.data_dir, {**settings, 'sdd_edit_maps': 'false'}
            )
            assert got == expected
            print('PASS base-only legacy parity, map/FASTA, 1/4/8 budgets:', tag, flush=True)
        for cells in (1, 3):
            conf = SimpleNamespace(
                threads=4,
                cells=cells,
                seed=424242,
                coverage=0.25,
                indel_frequency=0,
                sv_frequency=0,
            )
            sdd.write_text(
                damage_fixture(header, cells, 'breaks').rstrip('\n')
            )  # exercise final line without newline
            first = None
            for budget in [1, 2, 4, 5, 8]:
                got, m, stats = case(
                    f'breaks_{cells}_{budget}',
                    a.candidate,
                    a.data_dir,
                    {'total_thread_budget': budget},
                )
                assert m['sampled_peak_native_threads'] <= budget
                assert all(int(r) == 94 for r, _, _, _ in stats), stats
                if first is None:
                    first = got
                else:
                    assert first == got
            got, _, _ = case(
                f'breaks_{cells}_fasta', a.candidate, a.data_dir, {'sdd_edit_maps': 'false'}
            )
            assert got == first
            print(
                f'PASS corrected break cases, {cells} cells: conserved bases, 94 records, no-newline EOF, ordered hashes across 1/2/4/5/8, FASTA compatibility',
                flush=True,
            )
        # Merge duplicate and distinct events; deterministic thinning with
        # actual dose 2 vs expected 1, independent of pool scheduling.
        conf = SimpleNamespace(
            threads=4, cells=3, seed=424242, coverage=0.25, indel_frequency=0, sv_frequency=0
        )
        sdd.write_text(damage_fixture(header, conf.cells, 'breaks', dose=1))
        (work / 'second.sdd').write_text(
            damage_fixture(header, conf.cells, 'breaks', dose=1).replace('10000;', '20000;')
        )
        (work / 'actualDose.txt').write_text('2\n' * conf.cells)
        (work / 'secondDose.txt').write_text('2\n' * conf.cells)
        settings = {
            'merge_damages_from_multiple_particles': 'True',
            'number_of_particles_to_merge': 2,
            'primary_particles_simulated': 'test1,test2',
            'sddFilePath': '../zero_damage.sdd,../second.sdd',
            'adjust_damages_with_actual_dose': 'True',
            'actual_dose_delivered_data': '../actualDose.txt,../secondDose.txt',
        }
        x, _, _ = case('merge1', a.candidate, a.data_dir, {**settings, 'total_thread_budget': 1})
        y, _, _ = case('merge8', a.candidate, a.data_dir, {**settings, 'total_thread_budget': 8})
        z, _, _ = case(
            'merge4fa',
            a.candidate,
            a.data_dir,
            {**settings, 'total_thread_budget': 4, 'sdd_edit_maps': 'false'},
        )
        assert x == y == z
        print(
            'PASS merged SDD and actual-dose thinning deterministic across budgets and FASTA compatibility',
            flush=True,
        )
        # Invalid site: controlled exception, no FASTQs and no deadlock.
        sdd.write_text(damage_fixture(header, conf.cells).replace('1,1,1,0;', '1,999,1,0;'))
        dest = work / 'malformed'
        dest.mkdir()
        integration.params(work, dest, conf, True)
        replace_params(dest, {'total_thread_budget': 4})
        res = subprocess.run(
            [str(a.candidate.resolve()), 'parameters.txt'],
            cwd=dest,
            env={**os.environ, 'RADISEQ_DATA_DIR': str(a.data_dir.resolve())},
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=30,
        )
        assert res.returncode != 0 and 'SDD chromosome identifier outside model' in res.stdout, (
            res.stdout[-3000:]
        )
        assert not list((dest / 'fastq').glob('*.fastq.gz'))
        print('PASS malformed SDD worker failure propagates without output or deadlock', flush=True)


if __name__ == '__main__':
    main()
