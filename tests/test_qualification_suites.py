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
        # Preserve PR 308's 89 leaf commands and review the added nested
        # column-elasticity suite explicitly. Never drop a command to pass.
        order = (
            't3-vertical', 't3-spline', 't3-generality', 't3-rational', 't3-synchronized',
            'check-edge-generality', 't3-rust', 't3-python', 'demo', 'check-design-brep',
            'check-embedded-edges', 'check-column-elasticity', 'check-published-geometry', 't3-cylinder',
            'check-crossed-bending', 'check-inherited-corpus', 'check-local-thb',
            'check-continuity-followup', 'check-curved-pocket-fields',
        )
        self.assertCountEqual(driver.SUITES, order)
        self.assertEqual(driver.SUITES[:3], ('check-edge-generality', 't3-rust', 't3-python'))
        lines = []
        for name in order:
            out = subprocess.check_output([*driver.command(name), '-n'], cwd=ROOT, text=True)
            if name == 't3-rust':
                # Normalize precisely one reviewed change before comparing
                # to the old plan. No other flag, filter or command can move.
                self.assertEqual(out.splitlines(), ['T3_CHECKED_PROFILE=1 cargo test '
                                 '--locked --offline --profile checked --no-fail-fast'])
                lines.append('cargo test --locked --offline')
            elif name == 't3-python':
                # This preparation is additive. Keep discovery itself in
                # the historical signature, after the exact required build.
                prepare, replay, discover = out.splitlines()
                self.assertEqual(prepare, 'cargo build --locked --offline --release '
                                 '--target-dir target --bins --example compiled_sweep '
                                 '--example physical-grid-cells --example solve_polynomial_native '
                                 '--example native_mechanics_witness --example fieldcraft_variant '
                                 '--example mixed_moments')
                self.assertEqual(replay, 'OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 '
                                 'tests/references/verify_crossing_replay.py target/release/examples/mixed_moments')
                lines.append(discover)
            elif name == 'check-column-elasticity':
                commands = out.splitlines()
                self.assertEqual(len(commands), 1)
                self.assertIn('--manifest-path tools/column-elasticity/Cargo.toml --lib', commands[0])
                self.assertIn('--locked --offline --release', commands[0])
            elif name == 'check-published-geometry':
                # Require the additional positive column builder and retain
                # every pre-existing replay command in the frozen signature.
                commands = out.splitlines()
                self.assertEqual(commands.pop(2),
                                 'cargo build --locked --offline --release --example layered_section')
                lines.extend(commands)
            else:
                lines.extend(out.splitlines())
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
