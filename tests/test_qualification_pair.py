"""Only matching kernel and host evidence may form T4."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import qualification_pair as pair
sys.path.pop(0)


class Pair(unittest.TestCase):
    def setUp(self):
        temp = self.enterContext(tempfile.TemporaryDirectory())
        self.log = Path(temp) / 'fieldcraft.log'
        self.identity = dict(kernel='candidate', fieldcraft='fork', attempt='42-1')
        self.lines = ['test paired_spline_parent_load ... ok',
                      'test suite::iga_native_crossing_through_walls ... ok',
                      'test suite::iga_native_crossing_wall_support ... ok',
                      'test suite::iga_native_crossing_blind_floors ... ok',
                      'test suite::iga_native_oblique_drill ... ok',
                      'test suite::iga_native_oblique_pair ... ok',
                      'test suite::native_hex_2 ... ok',
                      json.dumps(self.identity, sort_keys=True)]
        self.log.write_text('\n'.join(self.lines))
        self.result = dict(source=dict(dirty=False, head_commit='candidate'),
                           attempt='42-1', base='before', status='pass', suites=pair.SUITES,
                           results={name: dict(exit=0) for name in pair.SUITES})
        self.result['results']['t3-rust']['shards'] = dict.fromkeys(pair.SHARDS)

    def test_strict_pair(self):
        verdict = pair.collect(self.result, self.log, self.identity, 'before')
        self.assertEqual(verdict['fieldcraft_log_sha256'], pair.file_hash(self.log))
        for key in self.identity:
            with self.assertRaises(ValueError):
                pair.collect(self.result, self.log, dict(self.identity, **{key: 'other'}), 'before')
        for change in (dict(status='incomplete'), dict(attempt='42-2'), dict(base='other'),
                       dict(suites=pair.SUITES[:-1]), dict(source=dict(dirty=True))):
            with self.assertRaises(ValueError):
                pair.collect(dict(self.result, **change), self.log, self.identity, 'before')
        for line in self.lines:
            self.log.write_text('\n'.join(x for x in self.lines if x != line))
            with self.assertRaises(ValueError):
                pair.collect(self.result, self.log, self.identity, 'before')

    def test_dependency_paths(self):
        root = self.log.parent
        deps = [dict(name='solidcraft-trivariate', path=str(root)),
                dict(name='column-elasticity', path=str(root / 'tools/column-elasticity'))]
        packages = [dict(name='fieldcraft-iga-step', dependencies=deps)]
        pair.check_dependencies(packages, root)
        with self.assertRaises(ValueError):
            pair.check_dependencies(packages, root / 'different')
        deps.pop()
        with self.assertRaises(ValueError):
            pair.check_dependencies(packages, root)

    def test_actual_commands_and_failure(self):
        with patch.object(pair, 'pair', return_value=self.identity), \
                patch.object(pair, 'check_checkout') as checked, \
                patch.object(pair, 'check_dependencies'), \
                patch.object(pair.subprocess, 'check_output', return_value=b'{"packages":[]}'), \
                patch.object(pair.subprocess, 'run') as command, patch('builtins.print'):
            pair.run()
            self.assertEqual(checked.call_count, 4)
            native, build, tests, ignored = command.call_args_list
            self.assertIn('paired_splines', native.args[0])
            self.assertEqual(native.kwargs['cwd'], Path('SolidCraftTrivariate/tools/column-elasticity'))
            self.assertIn('fieldcraft', build.args[0])
            self.assertIn('fieldcraft-cli', build.args[0])
            self.assertIn('--workspace', tests.args[0])
            self.assertIn('--ignored', ignored.args[0])
            for call in command.call_args_list:
                self.assertIn('--locked', call.args[0])
                self.assertTrue(call.kwargs['check'])
            command.side_effect = OSError
            with self.assertRaises(OSError):
                pair.run()
