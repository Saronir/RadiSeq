"""Check the retained-tool launcher without running any external simulators."""
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import fast_five


class ComparisonTest(unittest.TestCase):
    def test_only_retained_tools_and_new_binary(self):
        with tempfile.TemporaryDirectory() as tmp:
            suite = Path(tmp)
            expected = {'dev','original','modern','randomreadsmg','ngsngs'}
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
                    self.assertEqual(set(config), expected)
                    self.assertTrue(config['dev']['exe'].endswith('/objects-native/lto/RadiSeq'))
                    for key in expected - {'dev'}:
                        self.assertEqual(config[key], cfg[key])

            argv = ['fast_five.py','--suite',tmp,'--out',str(suite/'results')]
            with patch.object(sys,'argv',argv), patch('subprocess.run',side_effect=inspect), \
                    patch('subprocess.check_output',side_effect=['0123456','']):
                fast_five.main()
            self.assertEqual(calls, ['make','bash'])
            self.assertEqual(json.loads(source.read_text()), cfg)


if __name__ == '__main__':
    unittest.main()
