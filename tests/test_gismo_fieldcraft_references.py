"""Archived mechanical inputs are regression evidence, not a fresh solve."""

import hashlib
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

ROOT = Path(__file__).parent / 'references' / 'gismo_elasticity'
SPEC = importlib.util.spec_from_file_location('fieldcraft_oracle', ROOT / 'oracle.py')
ORACLE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ORACLE)


class FieldCraftReferences(unittest.TestCase):
    def test_exact_sources_canonical_maps_and_boundary_sets(self):
        index = ROOT / 'manifests' / 'index.json'
        self.assertEqual(hashlib.sha256(index.read_bytes()).hexdigest(),
                         '79188b1c7c522b2d8aec5d92399a93868b52087f72db1f866a106421335fcbc7')
        cases = set()
        for row in ORACLE.load_index(index)['entries']:
            if row['level']:
                continue
            m = ORACLE.load_manifest(index.parent / row['path'], index)
            self.assertEqual(m['case'], row['case'])
            cases.add(m['case'])
        self.assertEqual(cases, set(ORACLE.FROZEN_CASES))

    def test_wrong_load_side_and_coefficient_refused_even_without_index(self):
        path = ROOT / 'manifests' / 'fieldcraft_x64_y64_h0.json'
        with tempfile.TemporaryDirectory() as work:
            bad = Path(work) / path.name
            for change in ('load', 'coefficient'):
                m = json.loads(path.read_bytes())
                if change == 'load':
                    m['frozen_boundary_sets']['load_faces'][0]['side'] = 'v1'
                else:
                    m['cells'][0]['controls_homogeneous'][0][0] += 1
                bad.write_text(json.dumps(m))
                reason = 'support/load faces' if change == 'load' else 'controls do not match'
                with self.assertRaisesRegex(ValueError, reason):
                    ORACLE.load_manifest(bad)
