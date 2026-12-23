"""Exercise the T3 driver without starting or crediting any qualification."""
import contextlib
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import qualification_suites as driver
sys.path.pop(0)


class QualificationSuites(unittest.TestCase):
    def test_expanded_gate(self):
        # Snapshot of 931df713's 89 leaf commands, in order. Never drop one
        # to get a pass. Review additions against the previous plan explicitly.
        lines = []
        for name in driver.SUITES:
            out = subprocess.check_output([*driver.command(name), '-n'], cwd=ROOT, text=True)
            lines.extend(out.splitlines())
        self.assertIn('cargo test --locked --offline --no-fail-fast', lines)
        lines = [line.replace(' --no-fail-fast', '') for line in lines]
        signature = hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest()
        self.assertEqual(len(lines), 89)
        self.assertEqual(signature, '8db543788a9c88aa3cf7409b40d0bf3e2cdb3082352c8c1bbb750760de0b8ab1')

    def simulate(self, bad=(), change=None):
        with tempfile.TemporaryDirectory() as work, contextlib.redirect_stdout(io.StringIO()), \
                contextlib.redirect_stderr(io.StringIO()):
            root = Path(work)
            out = root / 'logs'
            ran = []

            def state(path):
                return dict(head_commit='changed' if change == len(ran) else 'single', dirty=False)

            def command(name):
                ran.append(name)
                return [sys.executable, '-c', f'print({name!r}); exit({int(name in bad)})']

            with patch.object(driver, 'command', command), patch.object(driver, 'source_state', state):
                code = driver.qualify(root, out)
            report = json.loads((out / 'summary.json').read_text())
            for name in ran:
                self.assertEqual((out / (name+'.log')).read_text().strip(), name)
            self.assertEqual(list(report['results']), ran)
            return code, report

    def test_multiple_failures_do_not_hide_later_suites(self):
        bad = ('t3-rust', 'check-embedded-edges')
        code, report = self.simulate(bad)
        self.assertNotEqual(code, 0)
        self.assertEqual(report['status'], 'fail')
        self.assertEqual(tuple(report['results']), driver.SUITES)
        self.assertEqual(tuple(n for n, r in report['results'].items() if r['exit']), bad)

    def test_source_drift_stops_the_run(self):
        code, report = self.simulate(change=2)
        self.assertNotEqual(code, 0)
        self.assertEqual(report['status'], 'source changed')
        self.assertEqual(len(report['results']), 2)

    def test_all_required(self):
        code, report = self.simulate()
        self.assertEqual((code, report['status']), (0, 'pass'))
        self.assertEqual(len(report['results']), len(driver.SUITES))
