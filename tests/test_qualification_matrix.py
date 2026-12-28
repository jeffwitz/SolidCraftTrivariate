"""Exercise the matrix with synthetic commands, never with partial T3 credits."""
import contextlib
import io
import json
from pathlib import Path
import sys
from types import SimpleNamespace
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import qualification_matrix as matrix
import qualification_suites as driver
import qualification_rust as rust
sys.path.pop(0)


def cargo_plan():
    def target(kind, name, path):
        return dict(kind=[kind], name=name, src_path='/repo/' + path,
                    test=kind != 'example', doctest=kind == 'lib')
    return dict(packages=[dict(manifest_path='/repo/Cargo.toml', targets=[
        target('lib', 'sample', 'src/lib.rs'), target('bin', 'tool', 'src/main.rs'),
        target('test', 'cli', 'tests/cli.rs'), target('test', 'brand_new', 'tests/new.rs'),
        target('example', 'demo', 'examples/example.rs')])])


OK = 'test result: ok. 1 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out; finished in 0.1s'
EXAMPLE = '{"reason":"compiler-artifact","profile":{"test":false},"target":{"name":"demo","kind":["example"]}}'
LOGS = {
    't3-rust-a': '\n'.join(['     Running tests/cli.rs (exe)', OK, EXAMPLE]),
    't3-rust-b': '\n'.join(['     Running unittests src/lib.rs (exe)', OK, '   Doc-tests sample', OK]),
    't3-rust-c': '\n'.join(['     Running tests/new.rs (exe)', OK.replace('0 filtered', '6 filtered'), OK]),
    't3-rust-d': '\n'.join(['     Running unittests src/main.rs (exe)', OK]),
}


class Matrix(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.enterContext(patch.object(rust, 'timings', return_value={
            'src/lib.rs': 20000, 'src/main.rs': 8000, 'tests/cli.rs': 6000, 'doctests': 0,
        }))
        self.source = dict(head_commit='one', git_tree='tree', dirty=False,
                           source_tree_sha256='hash', cargo_lockfiles={'Cargo.lock': 'lock'})

    def generate(self, bad=None):
        def execute(root, folder, name):
            (folder / f'{name}.log').write_text(LOGS.get(name, name))
            return int(name == bad)

        with patch.object(driver, 'execute', execute), contextlib.redirect_stdout(io.StringIO()), \
                patch.object(driver, 'source_state', return_value=self.source):
            for group, suites in matrix.GROUPS.items():
                spec = matrix.part(group, 'run-1', 'parent')
                code = driver.qualify(self.root, self.root / group, part=spec)
                self.assertEqual(code, int(bad in suites))

    def collect(self):
        with patch.object(rust, 'discover', side_effect=cargo_plan):
            return matrix.collect(self.root, self.source, 'run-1', 'parent')

    def test_exact_coverage(self):
        self.generate()
        report = self.collect()
        self.assertEqual(report['status'], 'pass')
        self.assertEqual(tuple(report['results']), driver.SUITES)
        self.assertEqual(len(report['results']), 18)
        shards = report['results']['t3-rust']['shards']
        self.assertEqual(set(shards), set(rust.SHARDS))
        self.assertEqual(sum(r['tests'] for r in shards.values()), 5)
        self.assertEqual(sum(r['examples'] for r in shards.values()), 1)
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
            record['results']['t3-rust-a'][key] = value
            path.write_text(json.dumps(record))
            with self.subTest(key=key), self.assertRaises(ValueError):
                self.collect()
        path.write_text(original)
        log = path.parent / 't3-rust-a.log'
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

    def test_collection_requires_real_coverage_even_with_matching_digests(self):
        self.generate()
        for group, name, invalid in [
            ('rust', 't3-rust-a', LOGS['t3-rust-a'].replace(EXAMPLE, '')),
            ('rust', 't3-rust-a', LOGS['t3-rust-a'] + '\n' + EXAMPLE),
            ('rust', 't3-rust-a', LOGS['t3-rust-a'].replace('0 filtered', '1 filtered')),
            ('rust-b', 't3-rust-b', LOGS['t3-rust-b'].split('   Doc-tests')[0]),
            ('rust-c', 't3-rust-c', LOGS['t3-rust-c'].replace('new.rs', 'cli.rs')),
            ('rust-d', 't3-rust-d', LOGS['t3-rust-d'] + '\n' + OK),
        ]:
            folder = self.root / group
            summary = folder / 'summary.json'
            original = summary.read_text()
            log = folder / f'{name}.log'
            log.write_text(invalid)
            record = json.loads(original)
            record['results'][name]['log_sha256'] = matrix.file_hash(log)
            summary.write_text(json.dumps(record))
            with self.subTest(group=group, invalid=invalid), self.assertRaises(ValueError):
                self.collect()
            log.write_text(LOGS[name])
            summary.write_text(original)

    def test_discovery_not_timing_history_controls_coverage(self):
        a, b, c, d = rust.plans(cargo_plan()).values()
        common = ('cargo', 'test', '--locked', '--offline', '--profile', 'checked', '--no-fail-fast')
        self.assertEqual(a.commands, ((*common, '--test', 'cli'),
                                     ('cargo', 'build', '--locked', '--offline', '--profile',
                                      'checked', '--examples', '--message-format=json-render-diagnostics')))
        self.assertEqual(b.commands, ((*common, '--lib'), (*common, '--doc')))
        self.assertEqual(b.tests, ('src/lib.rs', 'Doc-tests sample'))
        self.assertEqual(c.commands, ((*common, '--test', 'brand_new'),))
        self.assertEqual(d.commands, ((*common, '--bin', 'tool'),))
        with patch.object(rust, 'discover', side_effect=cargo_plan), \
                patch.object(rust.subprocess, 'run') as command, contextlib.redirect_stdout(io.StringIO()):
            command.side_effect = [SimpleNamespace(returncode=code) for code in (1, 0)]
            self.assertEqual(rust.run('t3-rust-b'), 1)
            self.assertEqual([call.args[0] for call in command.call_args_list], list(b.commands))
            for call in command.call_args_list:
                self.assertEqual(call.kwargs['env']['T3_CHECKED_PROFILE'], '1')

    def test_unhandled_build_selection_and_empty_shard_fail_closed(self):
        for change in [{'required-features': ['extra']}, {'kind': ['custom-build']},
                       {'test': False}]:
            data = cargo_plan()
            data['packages'][0]['targets'][2].update(change)
            with self.subTest(change=change), self.assertRaises(ValueError):
                rust.plans(data)

    def test_changed_metadata_and_unseen_targets(self):
        data = cargo_plan()
        targets = data['packages'][0]['targets']
        targets.extend(dict(targets[2], name=f'add_{i}', src_path=f'/repo/tests/add_{i}.rs')
                       for i in range(50))
        expected = rust.plans(data)
        targets.reverse()
        self.assertEqual(rust.plans(data), expected)
        for plan in expected.values():
            self.assertTrue(any('add_' in path for path in plan.tests))
        targets.append(targets[0])
        with self.assertRaises(ValueError):
            rust.plans(data)

    def test_missing_and_duplicate_partition_members(self):
        package, = cargo_plan()['packages']
        plans = rust.plans(cargo_plan())
        for wrong in [dict(plans, **{'t3-rust-c': plans['t3-rust-d']}),
                      {name: p for name, p in plans.items() if name != 't3-rust-d'},
                      dict(plans, **{'t3-rust-c': rust.Plan((), (), ())})]:
            with self.assertRaises(ValueError):
                rust.check_coverage(package, wrong)

    def test_last_shard_failure_is_binding(self):
        self.generate('t3-rust-d')
        with self.assertRaises(ValueError):
            self.collect()
