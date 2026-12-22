"""Publication checks on retained bytes only, never on a new reserved draw."""

import random
import sys
import tempfile
import unittest
import warnings
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
try:
    from check_reference_geometry import check_archive_members, check_station_evidence
finally:
    sys.path.pop(0)

EVIDENCE = ROOT / 'docs/results/station-shells/evidence.zip'


class StationEvidence(unittest.TestCase):
    def test_published_recipes_and_step_are_bound_to_the_table(self):
        check_station_evidence(EVIDENCE)
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / EVIDENCE.name
            audit = EVIDENCE.with_name('audit.tsv').read_bytes()
            path.with_name('audit.tsv').write_bytes(audit + b'\n')
            with self.assertRaisesRegex(RuntimeError, 'Changed shell audit table'):
                check_station_evidence(path)

    def test_member_order_is_free_but_bytes_and_ownership_are_not(self):
        import hashlib
        rng = random.Random(20261222)
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / 'evidence.zip'
            for i in range(50):
                entries = [(f'case-{i}.{ext}', rng.randbytes(64)) for ext in ('step', 'recipe.json')]
                hashes = {k: hashlib.sha256(v).hexdigest() for k, v in entries}
                rng.shuffle(entries)
                first, second = entries
                for rows, reason in [
                    (entries, None),
                    ([first], 'Missing'),
                    ([first, first, second], 'duplicate'),
                    ([first, second, ('extra.step', b'')], 'unverified'),
                    ([(first[0], second[1]), second], 'Frozen input differs'),
                ]:
                    with warnings.catch_warnings(), zipfile.ZipFile(path, 'w') as archive:
                        warnings.filterwarnings('ignore', 'Duplicate name', UserWarning)
                        for k, v in rows:
                            archive.writestr(k, v)
                    before = path.read_bytes()
                    if reason is None:
                        check_archive_members(path, hashes)
                    else:
                        with self.assertRaisesRegex(RuntimeError, reason):
                            check_archive_members(path, hashes)
                    self.assertEqual(path.read_bytes(), before)
