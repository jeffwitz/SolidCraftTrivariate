"""Structural pre-run gates for the frozen solver-neutral C0 manifests."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts/benchmarking/gismo_fieldcraft"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import manifest  # noqa: E402
import oracle  # noqa: E402

EXPECTED_C0_FACE_PAIRS = {0: 11, 1: 164, 2: 1616}


class ManifestStructureTests(unittest.TestCase):
    def test_five_frozen_cases_have_the_preregistered_dofs_and_maps(self) -> None:
        for case in manifest.CASES:
            for level in (0, 1, 2):
                with self.subTest(case=case, level=level):
                    payload = manifest.build_manifest(ROOT, case, level)
                    space = payload["space"]
                    self.assertEqual(space["cell_count"], 10 * (8**level))
                    self.assertEqual(space["scalar_ndof"], manifest.EXPECTED_SCALAR_DOFS[level])
                    self.assertEqual(space["vector_ndof"], 3 * manifest.EXPECTED_SCALAR_DOFS[level])
                    self.assertEqual(len(payload["c0_faces"]), EXPECTED_C0_FACE_PAIRS[level])
                    self.assertEqual(len(payload["cells"]), space["cell_count"])
                    self.assertEqual(len(payload["implementation_maps"]["rust"]["patch_order"]), len(payload["cells"]))
                    self.assertEqual(
                        payload["implementation_maps"]["rust"]["local_to_global_scalar"],
                        payload["implementation_maps"]["gismo_expected"]["local_to_global_scalar"],
                    )

    def test_every_face_pair_is_an_exact_c0_identification(self) -> None:
        for case in manifest.CASES:
            for level in (0, 1, 2):
                with self.subTest(case=case, level=level):
                    payload = manifest.build_manifest(ROOT, case, level)
                    local_ids = {
                        cell["id"]: cell["scalar_dofs"]
                        for cell in payload["cells"]
                    }
                    for face in payload["c0_faces"]:
                        left = local_ids[face["first"]["patch"]]
                        right = local_ids[face["second"]["patch"]]
                        for local_left, local_right in face["local_node_pairs"]:
                            self.assertEqual(left[local_left], right[local_right])

    def test_boundary_sets_and_mapping_hashes_are_present(self) -> None:
        for case in manifest.CASES:
            with self.subTest(case=case):
                payload = manifest.build_manifest(ROOT, case, 0)
                sets = payload["frozen_boundary_sets"]
                self.assertTrue(sets["support_faces"])
                self.assertTrue(sets["load_faces"])
                for implementation, mapping in payload["implementation_maps"].items():
                    self.assertEqual(
                        payload["mapping_hashes"]["rust" if implementation == "rust" else "gismo_expected"],
                        manifest.sha256_bytes(manifest.canonical_json(mapping)),
                    )

    def test_frozen_manifests_pass_independent_source_oracle(self) -> None:
        directory = Path(__file__).resolve().parent / "manifests"
        index_path = directory / "index.json"
        index = oracle.load_index(index_path)
        self.assertEqual(len(index["entries"]), 15)
        for entry in index["entries"]:
            with self.subTest(path=entry["path"]):
                value = oracle.load_manifest(directory / entry["path"], index_path)
                self.assertEqual(value["case"], entry["case"])
                self.assertEqual(value["space"]["level"], entry["level"])

    def test_scipy_assembly_and_solve_remain_locked(self) -> None:
        with self.assertRaisesRegex(RuntimeError, "pre-run gates"):
            oracle.assemble_reference()
        with self.assertRaisesRegex(RuntimeError, "frozen protocol"):
            oracle.solve_reference()


if __name__ == "__main__":
    unittest.main()
