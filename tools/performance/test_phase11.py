"""Exercise timing accounting without generating large FASTQs."""
import tempfile
import unittest
from pathlib import Path

from phase11 import parse


class TraceTest(unittest.TestCase):
    def setUp(self):
        d=tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.folder=Path(d.name)
        self.row=dict(wall_s=6,fastq_bytes=601)
        self.log=self.folder/'process.log'
        self.text=''.join(f'P11 {key} {value}\n' for key,value in dict(
            pipeline=5,worker_generate=2,worker_pop=3,worker_push=0,
            writer_pop=1,credit_wait=4,close=0.25,commit=0.5,fastq_sync=0.4).items())
        for i,size in enumerate([200,200,100,100,1]):
            self.text+=f'P11_WINDOW {i} {i+1} {128 if i<4 else 1} {size} 0.6 0.2 0.2 0.1 -1 -1 -1\n'

    def test_times_and_rates(self):
        self.log.write_text(self.text)
        row=parse(self.folder,self.row)
        self.assertAlmostEqual(row['write_off_cpu'],2)
        self.assertAlmostEqual(row['other_wall'],0.25)
        self.assertAlmostEqual(row['early_GB_s']/row['late_GB_s'],2)

    def test_reject_incomplete_or_impossible_trace(self):
        for broken in (self.text.replace('P11 close','missing close'),self.text+'P11 close 0.25\n',
                       self.text.replace('4 5 1 1 ', '4 5 1 9 '),
                       self.text.replace('P11_WINDOW 3 4','P11_WINDOW 2 4'),
                       self.text.replace('fastq_sync 0.4','fastq_sync 1')):
            self.log.write_text(broken)
            with self.assertRaises(ValueError):
                parse(self.folder,self.row)


if __name__=='__main__':
    unittest.main()
