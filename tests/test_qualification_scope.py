"""Exercise both dispatch shortcuts on real local Git trees."""
from contextlib import chdir
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import qualification_scope as dispatch
sys.path.pop(0)


class Scope(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.enterContext(chdir(temp.name))
        dispatch.git('init', '-q', '-b', 'main')
        self.note = Path('docs/capabilities/one.md')
        self.note.parent.mkdir(parents=True)
        self.note.write_text('note')
        Path('src').mkdir()
        Path('src/code.rs').write_text('fn main() {}')
        self.base = self.commit()

    def commit(self):
        dispatch.git('add', '-A')
        dispatch.git('-c', 'user.name=Scope', '-c', 'user.email=scope@example.org',
                     '-c', 'commit.gpgsign=false', 'commit', '-qm', 'sample')
        return dispatch.git('rev-parse', 'HEAD').decode().strip()

    def check_pr(self, expected):
        self.assertEqual(dispatch.scope('pull_request', 'refs/pull/42/merge',
                                        self.commit(), self.base), expected)

    def test_only_plain_notes(self):
        self.note.write_text('edit')
        Path('docs/STATUS.md').write_text('summary')
        self.check_pr('prose')
        self.note.chmod(0o755)
        self.check_pr('integration')
        self.note.unlink()
        self.note.symlink_to('../../src/code.rs')
        self.check_pr('integration')
        self.note.unlink()
        self.check_pr('prose')
        Path('docs/job.recipe.json').write_text('{}')
        self.check_pr('integration')
        Path('docs/job.recipe.json').unlink()
        manual = Path('docs/capabilities/desktop-native-simulation-companion.md')
        manual.write_text('delivered with the workstation')
        self.check_pr('integration')
        manual.unlink()
        Path('src/code.rs').rename('docs/capabilities/renamed.md')
        self.check_pr('integration')

    def test_no_hidden_paths_or_unknown_bases(self):
        self.assertFalse(dispatch.prose_only(self.base, self.base))
        Path('docs/capabilities/a.md\nforeign.md').write_text('two')
        self.check_pr('integration')
        with self.assertRaises(ValueError):
            dispatch.scope('pull_request', '', self.base, self.base)
        current = dispatch.git('rev-parse', 'HEAD').decode().strip()
        with self.assertRaises(ValueError):
            dispatch.scope('pull_request', '', current, '')
        with self.assertRaises(subprocess.CalledProcessError):
            dispatch.scope('pull_request', '', current, '0' * 40)

    def test_only_exact_scheduled_main(self):
        def plan(event='schedule', ref='refs/heads/main'):
            return dispatch.scope(event, ref, self.base, '')
        self.assertEqual(plan(), 'full')
        dispatch.git('tag', '--no-sign', 'qualified/other')
        self.assertEqual(plan(), 'full')
        dispatch.git('tag', '--no-sign', 'qualified/' + self.base)
        self.assertEqual(plan(), 'marked')
        self.assertEqual(plan('workflow_dispatch'), 'full')
        self.assertEqual(plan(ref='refs/heads/topic'), 'full')
        self.note.write_text('newer')
        self.base = self.commit()
        self.assertEqual(plan(), 'full')
        dispatch.git('tag', '--no-sign', 'qualified/' + self.base, 'HEAD^')
        with self.assertRaises(ValueError):
            plan()
