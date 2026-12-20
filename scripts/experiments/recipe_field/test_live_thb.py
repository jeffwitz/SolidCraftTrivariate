"""The active revision, not the published field, determines the fitted problem."""

from copy import deepcopy
import io
import json
from contextlib import redirect_stdout
import unittest
from zipfile import ZipFile

import numpy as np
import elastic
from crossing import Block
from fitted_rebuild import recipe
from fitted_solve import physics, equilibrium
from fitted_view import values
from jumps import indicators
from live_thb import inputs
from maps import Field, affine_control
from space import Mesh, Space, ROOT
from test_field import pair
from fieldcraft_study import fitted_job


def design():
    with ZipFile(ROOT / "docs/results/opening-bevel-fit/inputs.zip") as z:
        return json.loads(z.read("feature.json"))


def job(t=(0.0, 0.0, -1.0), young=70_000.0, nu=0.33):
    return fitted_job(
        dict(
            fixed="start",
            loaded="end",
            traction=list(map(float, t)),
            young=young,
            nu=nu,
            order=6,
        ),
        ["start", "end"],
    )


class Linked(unittest.TestCase):
    def test_require_complete_recipe(self):
        x = design()
        original = recipe(x)
        for change in (
            lambda f: f["edits"].pop(),
            lambda f: f["edits"][2]["operation"].update(setback_first_mm=[1, 5]),
            lambda f: f["edits"][1].update(cap="start"),
            lambda f: f["edits"][0]["request"].update(entry_face_identity="[]"),
            lambda f: f["section"]["treatments"].append({}),
            lambda f: next(
                b for b in f["body"]["boundary_regions"] if b["feature"] == "end"
            ).update(lineage={}),
        ):
            y = deepcopy(x)
            change(y)
            with self.assertRaises(ValueError):
                recipe(y)
        y = deepcopy(x)
        y["edits"][0]["request"]["depth"] = {"numerator": 39, "denominator": 1}
        self.assertNotEqual(recipe(y).floor, original.floor)

    def test_bad_controls(self):
        for level in (-1, 4, True, 2.5):
            with self.assertRaises(ValueError):
                inputs(job(), level)
        for change in (
            lambda j: j.update(other=True),
            lambda j: j.update(order=5),
            lambda j: j["plan"].update(steps=[{}]),
            lambda j: j["material"].update(poisson=0.5),
            lambda j: j["material"].update(young_mpa=0),
            lambda j: j["loads"][0].update(vector_mpa=[0, 0, 0]),
            lambda j: j["loads"][0].update(vector_mpa=[False, 0, 1]),
            lambda j: j["loads"][0].update(select={"feature": "floor"}),
            lambda j: j["supports"][0].update(components=[0, 1]),
        ):
            j = job()
            change(j)
            with self.assertRaises(ValueError):
                inputs(j, 1)

    def test_seeded_affine_virtual_work_and_display(self):
        # Two rational charts, reversed coordinates on their common face.
        # Material, force, stress, equilibrium and the VTU must all use the same frame.
        # A unit top edge uses y(v)=(1.5v-.5v²)/(1+v-v²). Even for a
        # planar face the integral at q6 is not its analytic area. Predict
        # the *same discrete force* independently and retain the q6 defect.
        def measure(order, pieces):
            x, w = np.polynomial.legendre.leggauss(order)
            v = (np.arange(pieces)[:, None] + (x + 1) * 0.5) / pieces
            return (((1.5 - v + v * v) / (1 + v - v * v) ** 2) @ w).sum() / (2 * pieces)

        self.assertAlmostEqual(measure(6, 1), 0.9999994472160418, places=14)
        self.assertAlmostEqual(measure(16, 1), 1.0, places=13)
        rng = np.random.default_rng(54002)
        source = pair(True)
        for k in range(52):
            e = rng.uniform(1000, 250000)
            nu = rng.uniform(-0.35, 0.42)
            traction = rng.uniform(-2, 2, 3)
            act = job(traction, e, nu)
            self.assertEqual(inputs(act, k % 4), 30000)
            lame, t = physics(act)
            scale = rng.uniform(0.25, 6)
            rotation = np.roll(np.eye(3), k % 3, axis=1)
            offset = rng.uniform(-9, 9, 3)
            blocks = []
            for i, (net, labels) in enumerate(
                zip(source.nets, source.tags, strict=True)
            ):
                h = net.copy()
                h[..., :3] = scale * h[..., :3] @ rotation + h[..., 3:] * offset
                blocks.append(Block((i,), h, labels))
            mesh = Mesh(blocks)
            space = Space(mesh, [k % 2, 0])
            x = affine_control(space)
            a = rng.normal(size=(3, 3))
            d = x @ a.T
            with redirect_stdout(io.StringIO()):
                matrix, f, audit = elastic.assemble(space, 6, lame=lame, traction=t)
            area = scale**2 * (measure(6, 1 << (k % 2)) + measure(6, 1))
            np.testing.assert_allclose(f.sum(0), area * traction, rtol=1e-10)
            self.assertLess(abs(audit["area"] / (scale**2 * 2) - 1), 1e-4)
            strain = (a + a.T) / 2
            exact = (
                e
                / (1 + nu)
                * (strain + np.eye(3) * nu * np.trace(strain) / (1 - 2 * nu))
            )
            np.testing.assert_allclose(
                np.vdot(d, elastic.apply(matrix, d)),
                audit["volume"] * np.vdot(exact, strain),
                rtol=2e-10,
            )
            field = Field(space, d, lame)
            _, diag = indicators(field)
            self.assertLess(diag["rms_mpa"] / e, 1e-10)
            for i in range(2):
                y, _, u, g = field.evaluate(i, rng.uniform(0, 1, (4, 3)))
                pts, cells = values(y, u, g, 2, i, 0, lame)
                for tensor in (pts["point_stress_mpa"], cells["stress_mpa"]):
                    np.testing.assert_allclose(
                        tensor, np.stack([exact, exact]), atol=1e-7, rtol=1e-10
                    )

    def test_mechanical_veto(self):
        info = dict(
            imbalance=0, residual=0, energy=1, force=[2, 4, 0], area=2, volume=3
        )
        ref = dict(volume=3, top_area=2)
        t = np.array([1.0, 2.0, 0.0])
        equilibrium(info, ref, t)
        for key in ("imbalance", "residual", "energy", "force", "area", "volume"):
            with self.assertRaises(ValueError):
                equilibrium({**info, key: -1 if key == "energy" else 1}, ref, t)
