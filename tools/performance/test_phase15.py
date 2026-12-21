"""Tests for gzip EOF checks and the per-seed comparison."""
import gzip
from pathlib import Path
import tempfile
import unittest
import zlib

from phase15 import MODES, digest_mate, verify


class GzipAuditTest(unittest.TestCase):
    def test_members(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'reads.fastq.gz'
            chunks = [b'ACGTN'*300000, b'', b'mate tail\n']
            path.write_bytes(b''.join(chunks))
            plain = digest_mate(path, False)
            packed = b''.join(gzip.compress(c) for c in chunks)
            path.write_bytes(packed)
            self.assertEqual(digest_mate(path, True), plain)
            for broken in (packed[:-1], packed[:-8]+bytes(8), packed+b'bad', b''):
                path.write_bytes(broken)
                with self.assertRaises((EOFError, OSError, ValueError, zlib.error)):
                    digest_mate(path, True)

    def test_replay(self):
        rows = [dict(stage=name, seed=15, repeat=2, pairs=20, r1_bytes=125, r2_bytes=75,
                     r1_sha256='a', r2_sha256='b', fastq_bytes=200 if name=='plain' else 68)
                for name in MODES]
        verify(rows)
        self.assertEqual(rows[2]['size_pct'], 34)
        for bad in (rows[:-1], rows[:2]+rows[:1]):
            with self.assertRaises(ValueError):
                verify(bad)
        for key in ('r1_sha256', 'r2_sha256', 'seed', 'pairs', 'r2_bytes'):
            with self.assertRaises(ValueError):
                verify(rows[:2]+[dict(rows[2], **{key: 'mismatch'})])


if __name__ == '__main__':
    unittest.main()
