"""C0 conformity and physical oracles for the local rim, not peak accuracy."""

from copy import deepcopy
from fractions import Fraction as Q
from importlib.util import find_spec
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import numpy as np
import test_local_rim as g

ROOT = g.geo.ROOT
sys.path.insert(0, str(ROOT / "scripts"))
from native_analysis import (  # noqa: E402
    recipe_driver as driver,
    rim_space as vol,
    recipe_elastic as solver,
)
from native_analysis.recipe_space import columns, OutsideRecipe, lame  # noqa: E402

JOB = ROOT / "docs/results/tutorial-pocket/job.json"
CERTIFIER = g.BIN / "physical-grid-cells"


def patch_test(s, material):
    # The affine field is assigned once per global index. Any inconsistent
    # sharing shows up on one or both elements, not just at a mesh node.
    a = np.array([[1.0, -2.0, 3.0], [0.0, 0.0, 4.0], [-1.0, 5.0, -1.0]])
    u = np.zeros((s.size, 3))
    for h, ids in zip(s.nets, s.ids, strict=True):
        u[ids.ravel()] = (h[:, :3] / h[:, 3:]) @ a.T + [1.0, 2.0, 3.0]
    eps = (a + a.T) / 2
    lam, mu = lame(material)
    expected = 2 * mu * eps + lam * np.trace(eps) * np.eye(3)
    pts = np.array(
        [[0.0, 0.0, 0.0], [1.0, 1.0, 1.0], [0.12, 0.51, 0.29], [0.37, 0.0, 0.89]]
    )
    for i in range(len(s.rows)):
        x, v, e, sig = s.response(i, u, pts, material)
        np.testing.assert_allclose(v, x @ a.T + [1.0, 2.0, 3.0], atol=2.0e-11)
        np.testing.assert_allclose(e, np.broadcast_to(eps, e.shape), atol=1.0e-10)
        np.testing.assert_allclose(
            sig, np.broadcast_to(expected, sig.shape), atol=1.0e-5
        )


def balance(r, v, a):
    assert r["c1_faces"] == 0 and r["c0_only_faces"] > 0
    assert r["relative_residual"] < 1.0e-8 and r["strain_energy_n_mm"] > 0
    np.testing.assert_allclose(
        [r["volume_mm3"], r["loaded_area_mm2"]], [v, a], rtol=1.0e-9
    )
    np.testing.assert_allclose(
        r["reaction_force_n"], [0.0, 0.0, a], rtol=1.0e-9, atol=1.0e-8
    )
    np.testing.assert_allclose(
        r["applied_force_n"], [0.0, 0.0, -a], rtol=1.0e-9, atol=1.0e-8
    )
    np.testing.assert_allclose(
        2 * r["strain_energy_n_mm"], r["external_work_n_mm"], rtol=1.0e-9
    )


@unittest.skipUnless(
    g.EXE.exists() and CERTIFIER.exists() and find_spec("gmpy2"),
    "build native examples and install gmpy2",
)
class RimField(unittest.TestCase):
    def test_patch_and_missing_neighbour(self):
        task = json.loads(JOB.read_bytes())
        for name, p, r, area in list(g.named())[:2]:
            b = g.native(p, "compile", "field")
            for kind in ("fillet", "chamfer"):
                with self.subTest(case=name, operation=kind):
                    f = g.treat(b, kind)
                    raw = json.dumps(f).encode()
                    s = driver.prepare(raw, task, CERTIFIER)
                    self.assertIsInstance(s, vol.Volume)
                    for row in s.rows:
                        self.assertGreater(Q(row["det_lower"]), 0)
                        self.assertLessEqual(Q(row["kappa_squared_upper"]), 50**2)
                    self.assertEqual(
                        len(vol.exterior(f["body"])) + 2 * s.rough, 6 * len(s.rows)
                    )
                    patch_test(s, task["material"])
                    with self.assertRaises(OutsideRecipe):
                        columns(CERTIFIER, raw, len(s.rows) - 1)
                    broken = deepcopy(s.rows)
                    # Perturb just one interior coefficient of a shared face.
                    row = broken[-1]
                    axis = next(j for j in range(3) if (j, 0) not in s.tags[-1])
                    idx = [1, 1, 1]
                    idx[axis] = 0
                    h = row["controls"][
                        np.ravel_multi_index(idx, np.add(row["degree"], 1))
                    ]
                    h[0] = str(Q(h[0]) + 1)
                    with self.assertRaisesRegex(ValueError, "nonconforming"):
                        vol.Volume(broken, raw)
                    if g.FULL:
                        v, a = g.expected(p, r, area, kind, 1)
                        energies = []
                        for q in (8, 12):
                            _, result = solver.solve(
                                s,
                                task["material"],
                                q,
                                lambda xy: np.array([0.0, 0.0, -1.0]),
                            )
                            balance(result, v, a)
                            energies.append(result["strain_energy_n_mm"])
                            print(name, kind, q, result, flush=True)
                        np.testing.assert_allclose(*energies, rtol=1.0e-5)

    def test_reopen(self):
        _, p, r, area = list(g.named())[1]
        b = g.native(p, "compile", "solve")
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "feature.json"
            out = Path(d) / "field"
            raw = json.dumps(g.treat(b, "fillet")).encode()
            path.write_bytes(raw)
            cmd = [
                sys.executable,
                ROOT / "scripts/solve_native.py",
                "--engine",
                "rust",
                "--model",
                path,
                "--job",
                JOB,
                "--output",
                out,
                "--preparation",
                "recipe",
            ]
            proc = subprocess.run(cmd, capture_output=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(path.read_bytes(), raw)
            encoded = (out / "result.json").read_text()
            self.assertNotIn("controls", encoded)
            res = json.loads(encoded)
            self.assertEqual(res["field_basis"], vol.BASIS)
            balance(res, *g.expected(p, r, area, "fillet", 1))
            cells, ev = driver.view(res, path, JOB)
            i, row = list(cells)[-1]
            for stresses in (True, False):
                values = ev(
                    i,
                    row,
                    np.array([[0.0, 0.0, 0.0], [1.0, 1.0, 1.0]]),
                    json.loads(JOB.read_bytes())["material"],
                    stresses=stresses,
                    point_cloud=False,
                )
                self.assertTrue(all(np.isfinite(v).all() for v in values))
            if find_spec("vtk"):
                from native_result_view import export_result

                self.assertTrue(export_result(out, path, JOB, "rust").exists())
            path.write_text(json.dumps(g.treat(b, "chamfer")))
            with self.assertRaisesRegex(ValueError, "changed"):
                driver.view(res, path, JOB)
