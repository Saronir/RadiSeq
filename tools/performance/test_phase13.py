"""Check accounting, absent block statistics, and fail-closed parser behavior."""
import tempfile
import unittest
from pathlib import Path

from phase13 import parse, device_gb


class Phase13Test(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder=Path(tmp.name)
        self.log=self.folder/'process.log'
        self.text=''.join(f'P13W {i} {i} {min(i,4)*100} {min(i,4)*0.8} {min(i,4)*0.3} {i*20}\n'
                          for i in range(7))
        self.text+='P13 2 0.02 0.8 0.6 0.1 0.81 0.9 2 0.5 0.1\n'

    def test_time_and_bytes(self):
        self.log.write_text(self.text)
        data=parse(self.folder,'reserve',400,7)
        self.assertAlmostEqual(data['tail_s'],2)
        self.assertAlmostEqual(data['off_cpu_s'],2)
        self.assertAlmostEqual(data['tail_device_GB'],40*512/1e9)
        self.assertAlmostEqual(data['q4_device_GB_s'],20*512/1e9)
        self.assertIsNone(device_gb(-1,6))
        self.assertIsNone(device_gb(7,6))

    def test_missing_or_inconsistent(self):
        for bad in (self.text.replace('P13W 1','P13W 2'),
                    self.text.replace('P13 2','P13 0'),
                    self.text.replace(' 2 0.5',' 1 0.5'),
                    self.text.replace(' 0.5 0.1',' 2.0 0.1'),
                    self.text.replace('P13W 6 6 400','P13W 6 6 401'),
                    self.text.replace('P13W 4 4','P13W 4 nan')):
            self.log.write_text(bad)
            with self.assertRaises(ValueError):
                parse(self.folder,'reserve',400,7)

    def test_no_reservation_on_control(self):
        self.log.write_text(self.text)
        with self.assertRaises(ValueError):
            parse(self.folder,'fd',400,7)


if __name__=='__main__':
    unittest.main()
