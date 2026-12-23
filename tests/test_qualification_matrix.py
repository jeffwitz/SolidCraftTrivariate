"""Exercise the matrix with synthetic commands, never with partial T3 credits."""
import contextlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import qualification_matrix as matrix
import qualification_suites as driver
sys.path.pop(0)


class Matrix(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.source = dict(head_commit='one', git_tree='tree', dirty=False,
                           source_tree_sha256='hash', cargo_lockfiles={'Cargo.lock': 'lock'})

    def generate(self, bad=None):
        def execute(root, folder, name):
            (folder / f'{name}.log').write_text(name)
            return int(name == bad)

        with patch.object(driver, 'execute', execute), contextlib.redirect_stdout(io.StringIO()), \
                patch.object(driver, 'source_state', return_value=self.source):
            for group, suites in matrix.GROUPS.items():
                spec = matrix.part(group, 'run-1', 'parent')
                code = driver.qualify(self.root, self.root / group, part=spec)
                self.assertEqual(code, int(bad in suites))

    def collect(self):
        return matrix.collect(self.root, self.source, 'run-1', 'parent')

    def test_exact_coverage(self):
        self.generate()
        report = self.collect()
        self.assertEqual(report['status'], 'pass')
        self.assertEqual(tuple(report['results']), driver.SUITES)
        self.assertEqual(len(report['results']), 18)
        for group in matrix.GROUPS:
            path = self.root / group / 'summary.json'
            self.assertEqual(json.loads(path.read_text())['status'], 'part passed')

    def test_no_missing_or_duplicate_suites_or_split_prerequisite(self):
        geometry = matrix.GROUPS['geometry']
        for extra in [(), ('t3-rust',), ('t3-cylinder',)]:
            changed = dict(extra=extra)
            if extra != ('t3-rust',):
                changed.update(geometry=geometry[:-1])
            with patch.dict(matrix.GROUPS, changed), self.assertRaises(ValueError):
                matrix.check_plan()

    def test_any_failure_is_binding(self):
        self.generate('check-embedded-edges')
        with self.assertRaises(ValueError):
            self.collect()

    def test_summary_is_not_a_qualification_by_itself(self):
        self.generate()
        path = self.root / 'rust' / 'summary.json'
        original = path.read_text()
        for key, value in [('head_commit', 'other'), ('dirty', True), ('git_tree', 'other'),
                           ('cargo_lockfiles', {}), ('source_tree_sha256', 'other')]:
            record = json.loads(original)
            record['source'][key] = value
            path.write_text(json.dumps(record))
            with self.subTest(key=key), self.assertRaises(ValueError):
                self.collect()
        for field in ['attempt', 'base', 'group']:
            record = json.loads(original)
            record['part'][field] = 'other'
            path.write_text(json.dumps(record))
            with self.subTest(key=field), self.assertRaises(ValueError):
                self.collect()
        for key, value in [('exit', 1), ('exit', False), ('seconds', -1), ('log_sha256', None)]:
            record = json.loads(original)
            record['results']['t3-rust'][key] = value
            path.write_text(json.dumps(record))
            with self.subTest(key=key), self.assertRaises(ValueError):
                self.collect()
        path.write_text(original)
        log = path.parent / 't3-rust.log'
        log.write_text('substituted')
        with self.assertRaises(ValueError):
            self.collect()
        log.unlink()
        with self.assertRaises(ValueError):
            self.collect()

    def test_attempt_cannot_be_completed_from_a_different_run(self):
        self.generate()
        (self.root / 'fields').rename(self.root / 'stale')
        with self.assertRaises(ValueError):
            self.collect()
