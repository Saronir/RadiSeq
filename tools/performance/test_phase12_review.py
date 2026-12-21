"""Check paired metrics and rejection of incomplete or mismatched saved runs."""
import unittest
from pathlib import Path

from phase12_review import compare, matched, read, windows

DATA=Path(__file__).resolve().parent/'results'


class ReviewTest(unittest.TestCase):
    def test_paired(self):
        # Rounded 7700X console rates can reconstruct approximate wall differences.
        rounds={}
        for row in read(DATA/'phase12-7700x-trials.csv'):
            rep=int(row['repeat'])
            if rep:
                rounds.setdefault(rep,{})[row['stage']]={'wall_s':9600/float(row['mbps'])}
        saved,gain=compare(rounds.values(),'fd','control')
        self.assertEqual([round(s) for s in saved],[-55,340,132,1604])
        self.assertAlmostEqual(gain,1.65,places=2)

    def test_trials(self):
        rows=read(DATA/'phase12-trials.csv')
        meta={'options':{'seed':424242,'repeats':4},'pairs':1000000}
        self.assertEqual(len(matched(rows,meta)),4)
        with self.assertRaises(ValueError):
            matched(rows[:-1],meta)
        rows[-1]['r1_sha256']='0'*64
        with self.assertRaises(ValueError):
            matched(rows,meta)

    def test_windows(self):
        trace=next(r for r in read(DATA/'phase11-quick-timing.csv')
                   if r['depth']=='80' and r['build']=='trace')
        path=DATA/'phase11-quick-80x-windows.csv'
        self.assertEqual(len(windows(path,trace)),19)
        with self.assertRaises(ValueError):
            windows(path,dict(trace,fastq_bytes=1))


if __name__=='__main__':
    unittest.main()
