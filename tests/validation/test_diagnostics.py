#!/usr/bin/env python3
import tempfile
import unittest
from pathlib import Path
from diagnostics import alignment_stats, cigar_reference_length, scan_fastq, check_mates


class Diagnostics(unittest.TestCase):
    def test_end_recovery(self):
        truth = {
            0: dict(chromosome='chr1', forward=True, start_1based=100),
            1: dict(chromosome='chr2', forward=False, start_1based=249),
            2: dict(chromosome='chr1', forward=True, start_1based=100),
            3: dict(chromosome='chr1', forward=True, start_1based=100),
            4: dict(chromosome='chr1', forward=True, start_1based=100),
        }

        def row(i, flag, chr, pos, mapq, cigar):
            return f'copy_read{i}\t{flag}\t{chr}\t{pos}\t{mapq}\t{cigar}\t*\t0\t0\tA\tI\n'

        lines = [
            row(0, 0, 'chr1', 100, 60, '150M'),
            row(1, 16, 'chr2', 100, 60, '75M1D74M'),
            row(2, 0, 'chr1', 102, 10, '2S148M'),
            row(3, 4, '*', 0, 0, '*'),
            row(4, 0, 'chr3', 100, 60, '150M'),
            row(4, 256, 'chr1', 100, 60, '150M'),
        ]
        d = alignment_stats(lines, truth, 2)
        c = d['counts']
        self.assertEqual(c['primary'], 5)
        self.assertEqual(c['mapped'], 4)
        self.assertEqual(c['exact_end'], 2)
        self.assertEqual(c['within_tolerance'], 3)
        self.assertEqual(c['within_tolerance_mapq20'], 2)
        self.assertEqual(c['wrong_contig_or_strand'], 1)
        self.assertEqual(c['unmapped'], 1)
        self.assertEqual(d['break_end_delta'], {0: 2, 2: 1})
        self.assertEqual(cigar_reference_length('4S10M1I2D3=2X5H'), 17)
        with self.assertRaises(RuntimeError):
            alignment_stats(lines[:-2], truth)

    def test_fastq(self):
        with tempfile.TemporaryDirectory() as t:
            a = Path(t) / 'R1.fq'
            b = Path(t) / 'R2.fq'
            a.write_text('@x/1\nACGN\n+\nIIII\n')
            b.write_text('@x/2\nTCGN\n+\nIIII\n')
            check_mates(a, b)
            d = scan_fastq(a, 4)
            self.assertEqual(d['reads'], 1)
            self.assertEqual(d['unknown_fraction'], 0.25)
            self.assertEqual(d['q30_fraction'], 1)
            b.write_text('@wrong/2\nACGT\n+\nIIII\n')
            self.assertRaises(RuntimeError, check_mates, a, b)
            a.write_text('@x_read0\nACGT\n+\nIIII\n')
            self.assertEqual(scan_fastq(a, 4, {0: b'ACGT'}, True)['sequence_mismatches'], 0)
            self.assertRaises(RuntimeError, scan_fastq, a, 4, {1: b'ACGT'})


if __name__ == '__main__':
    unittest.main()
