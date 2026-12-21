"""Check the two endpoints, failure handling and saved replay comparisons."""
import contextlib
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import Mock, patch

import phase14


class CompletionTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)/'payload'
        self.out = self.work/'reads'
        self.out.mkdir(parents=True)
        self.mates = [self.out/f'CELL_R{i}.fastq' for i in (1, 2)]
        for path in self.mates:
            path.write_bytes(b'example')

    def test_destination(self):
        self.assertEqual(phase14.destination(self.work, None, 2), self.work.parent)
        with self.assertRaisesRegex(ValueError, 'Phase 12 filesystem'):
            phase14.destination(self.work, self.out, 2)
        with self.assertRaises(FileNotFoundError):
            phase14.destination(self.work, self.out/'unmounted', 2)
        with patch('phase14.shutil.disk_usage', return_value=Mock(free=1)):
            with self.assertRaisesRegex(ValueError, 'Insufficient'):
                phase14.destination(self.work, None, 2)

    def test_endpoints(self):
        calls = []
        def observe(fd):
            calls.append(os.fstat(fd).st_ino)
        bench = Mock()
        bench.measure.return_value = dict(exit_code=0, wall_s=10)
        with patch('phase14.perf_counter', side_effect=[0, 10, 11, 11, 13, 13, 14, 14.25]), \
                patch('phase14.os.fsync', side_effect=observe):
            paths, row = phase14.measure(bench, [], self.work, {}, 30)
        self.assertEqual(paths, self.mates)
        self.assertEqual(calls, [p.stat().st_ino for p in self.mates+[self.out]])
        self.assertEqual(row, dict(exit_code=0, wall_s=10, synced_s=14.25, added_s=4.25,
                                   r1_sync_s=1, r2_sync_s=2, dir_sync_s=1))
        bench.validate.assert_not_called()
        bench.digest.assert_not_called()

    def test_reject_partial_or_failed_output(self):
        bench = Mock()
        bench.measure.return_value = dict(exit_code=1)
        with patch('phase14.os.fsync') as sync, self.assertRaises(RuntimeError):
            phase14.measure(bench, [], self.work, {}, 30)
        sync.assert_not_called()
        for index in range(3):
            with patch('phase14.os.fsync', side_effect=[None]*index+[OSError('I/O error')]):
                with self.assertRaises(OSError):
                    phase14.sync_pair(self.work)
        self.mates[1].unlink()
        with self.assertRaises(ValueError):
            phase14.sync_pair(self.work)
        self.mates[1].touch()
        with self.assertRaises(ValueError):
            phase14.sync_pair(self.work)
        self.mates[1].unlink()
        os.link(self.mates[0], self.mates[1])
        with self.assertRaises(ValueError):
            phase14.sync_pair(self.work)
        self.mates[1].unlink()
        self.mates[1].symlink_to(self.mates[0])
        with self.assertRaises(OSError):
            phase14.sync_pair(self.work)

    def test_audit_and_replay(self):
        bench = Mock()
        bench.validate.side_effect = lambda *args: dict(pairs=2, sampled=2, anchored=2,
            inward_fraction=1, header_differences=0, fastq_bytes=14)
        bench.digest.side_effect = lambda path: path.name
        meta = dict(cpus=8, pairs=2, reference_sha256='reference')
        ref = dict(seed=42, r1_sha256=self.mates[0].name, r2_sha256=self.mates[1].name, fastq_bytes=14)
        m = dict(status='complete', fastq_mode='finish', paired_end=True, read_length=150,
                 compression=False, thread_budget=8, effective_seed=42, executable_sha256='exe',
                 quality_sampler='indexed', base_call_method='avx512', reverse_complement='avx2',
                 reference_identity={'reference_sha256': 'reference'})
        (self.out/'simulation_manifest.json').write_text(json.dumps(m))
        def check(tool):
            phase14.validate(bench, self.work.parent, self.work, self.mates, tool,
                             {'sha256': 'exe'}, ref, meta)
        check('dev')
        for key in ('r1_sha256', 'r2_sha256', 'seed', 'fastq_bytes'):
            with patch.dict(ref, {key: 0}), self.assertRaises(ValueError):
                check('dev')
        with patch.dict(ref, r1_sha256='different'):
            check('ngsngs')
        meta['pairs'] = 3
        for tool in phase14.TOOLS:
            with self.assertRaises(ValueError):
                check(tool)

    def test_pairs_and_metrics(self):
        rows = [dict(tool=name, seed=42, wall_s=t, synced_s=end, added_s=end-t,
                     fastq_bytes=100, mbps=300/t, synced_mbps=300/end)
                for name, t, end in [('dev', 3, 3.1), ('ngsngs', 2.9, 3.5)]]
        with self.assertRaises(ValueError):
            phase14.summarize(rows[:1])
        with self.assertRaises(ValueError):
            phase14.summarize(rows+rows)
        with contextlib.redirect_stdout(io.StringIO()) as buf:
            result = phase14.summarize(rows)
        self.assertIn('-0.1000   wins 0/1', buf.getvalue())
        self.assertIn('+0.4000   wins 1/1', buf.getvalue())
        self.assertEqual(result[0]['mbps'], 100)
        self.assertAlmostEqual(result[1]['synced_mbps'], 300/3.5)


if __name__ == '__main__':
    unittest.main()
