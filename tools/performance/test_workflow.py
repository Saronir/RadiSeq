"""Check the retained-tool launcher without running any external simulators."""
import json
import random
import runpy
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import fast_five


class ComparisonTest(unittest.TestCase):
    def test_only_retained_tools_and_new_binary(self):
        self.check_launch({'dev','original','modern','randomreadsmg','ngsngs'}, [])

    def test_head_to_head_without_other_tools_installed(self):
        self.check_launch({'dev','ngsngs'}, ['--head-to-head'])

    def test_balanced_five(self):
        self.check_launch(set(fast_five.TOOLS), ['--repeats','5'])

    def test_sustained_profile_stays_local(self):
        with tempfile.TemporaryDirectory() as tmp:
            suite = Path(tmp)
            for name in ('run.sh', 'bench.py', 'report.py', 'audit.cpp'):
                (suite/name).touch()
            (suite/'.bench').mkdir()
            original = "PROFILES = {'standard': (120, 20)}"
            (suite/'adapters.py').write_text(original)
            clone = fast_five.sustained_suite(suite, suite/'copy')
            profiles = runpy.run_path(str(clone/'adapters.py'))['PROFILES']
            self.assertEqual(profiles, {'standard': (120,20), 'sustained': (120,80)})
            self.assertEqual((suite/'adapters.py').read_text(), original)
            self.assertTrue((clone/'.bench').samefile(suite/'.bench'))

    def check_launch(self, expected, flags):
        with tempfile.TemporaryDirectory() as tmp:
            suite = Path(tmp)
            cfg = {name: {'exe':'cached-'+name} for name in expected | {'art','sandy','wgsim'}}
            source = suite/'tools.json'
            source.write_text(json.dumps(cfg))
            calls = []

            def inspect(cmd, **kwargs):
                calls.append(cmd[0])
                if cmd[0] == 'bash':
                    active = set(cmd[cmd.index('--tools')+1].split(','))
                    config = json.loads(Path(cmd[cmd.index('--config')+1]).read_text())
                    self.assertEqual(active, expected)
                    if '--head-to-head' in flags:
                        rng = random.Random(int(cmd[cmd.index('--order-seed')+1]))
                        first = []
                        for _ in range(7):
                            pair = cmd[cmd.index('--tools')+1].split(',')
                            rng.shuffle(pair)
                            first.append(pair[0])
                        self.assertEqual(first[1:], ['ngsngs','dev']*3)
                    elif '--repeats' in flags:
                        rng = random.Random(int(cmd[cmd.index('--order-seed')+1]))
                        schedule = []
                        for _ in range(6):
                            row = cmd[cmd.index('--tools')+1].split(',')
                            rng.shuffle(row)
                            schedule.append(row)
                        for column in zip(*schedule[1:]):
                            self.assertEqual(set(column), expected)
                    else:
                        self.assertNotIn('--order-seed',cmd)
                    self.assertEqual(set(config), expected)
                    self.assertTrue(config['dev']['exe'].endswith('/objects-native/lto/RadiSeq'))
                    for key in expected - {'dev'}:
                        self.assertEqual(config[key], cfg[key])

            argv = ['fast_five.py','--suite',tmp,'--out',str(suite/'results'), *flags]
            with patch.object(sys,'argv',argv), patch('subprocess.run',side_effect=inspect), \
                    patch('subprocess.check_output',side_effect=['0123456','']):
                fast_five.main()
            self.assertEqual(calls, ['make','bash'])
            self.assertEqual(json.loads(source.read_text()), cfg)


if __name__ == '__main__':
    unittest.main()
