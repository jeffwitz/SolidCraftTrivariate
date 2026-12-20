"""One native revision for CAD, STEP and mechanics. See canonical-sweeps.md."""

from copy import deepcopy
from fractions import Fraction as Q
import json
from importlib.util import find_spec
from math import pi
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import numpy as np
import test_recipe_sweep as geo

from rails import evaluate as binomial  # noqa: E402

EXE = geo.EXE.with_name("compiled_sweep")
OCCT = os.getenv("SCT_SWEEP_OCCT")
sys.path.insert(0, str(geo.ROOT / "scripts"))
from native_analysis.recipe_space import Space, response  # noqa: E402
from native_analysis.recipe_driver import view, BASIS  # noqa: E402


def run(cmd, p, expect=True):
    r = subprocess.run(cmd, input=json.dumps(p).encode(), capture_output=True)
    if expect:
        if r.returncode or not r.stdout:
            raise AssertionError(r.stderr)
        return r.stdout
    assert r.returncode and not r.stdout and b"panicked" not in r.stderr, r.stderr


def compile_native(p):
    return json.loads(run([EXE, "compile", "test"], p))


def offset(floor=1, height=17):
    p = geo.ref.plate(3, 4, 0, 0)
    p["height_mm"] = height
    p["operations"][0]["z_interval_mm"] = [floor, height]
    return p


def verify_parents(f, rows):
    """Independently slice the serialized C0 lattice and match every coefficient."""
    body = f["body"]
    assert body["schema"] == "native_nurbs_body_v1"
    assert f["body_digest"] == f["section"]["replay"]["body_digest"]
    assert len(body["parents"]) == len(set(r["column"] for r in rows))
    for i, p in enumerate(body["parents"]):
        c = [r for r in rows if r["column"] == i]
        net = np.array(p["controls"], object).reshape(*p["shape"], 4)
        assert p["degrees"] == c[0]["degree"] and p["degrees"][2] == 2
        assert p["shape"][2] == 2 * len(c) + 1
        knots = [Q(*x) for x in p["knots"][2]]
        height = Q(*net[0, 0, -1, 2:])
        bounds = [Q(*x) / height for x in net[0, 0, ::2, 2:]]
        assert knots == [0] + [x for x in bounds for _ in range(2)] + [1]
        for j, r in enumerate(c):
            assert r["native_parent_id"] == p["id"] and r["layer"] == j
            raw = net[:, :, 2 * j : 2 * j + 3].reshape(-1, 4)
            assert len(raw) == len(r["controls"])
            gauge = raw[0, 3]
            assert all(
                Q(x, gauge) == Q(y)
                for x, y in zip(raw.flat, np.array(r["controls"]).flat, strict=True)
            )
    for face in body["boundary_regions"]:
        role = face["lineage"]["role"]
        if role in ("cap_start", "cap_end", "pocket_floor"):
            assert face["region"]["axis"] == 2
            continue
        clock = face["metadata"]["sketch_clock"]
        assert Q(clock["ratio"]) > 0
        col = next(
            i
            for i, p in enumerate(body["parents"])
            if p["id"] == face["region"]["parent"]
        )
        exposed = [r["wall"] for r in rows if r["column"] == col and r["wall"]]
        assert exposed
        for wall in exposed:
            assert face["lineage"]["sketch_entity_id"] == wall["entity"]
            assert face["lineage"]["operation_id"] == wall["operation"]
            assert clock["endpoints"] == wall["interval"]


@unittest.skipUnless(
    EXE.exists() and geo.EXE.exists(), "build both native sweep examples"
)
class Canonical(unittest.TestCase):
    def test_seeded(self):
        for i, (p, v) in enumerate(geo.generated()):
            if i >= 3 and os.getenv("SCT_SWEEP_FULL") != "1":
                break
            with self.subTest(i=i):
                f = compile_native(p)
                rows = geo.decode(f)
                verify_parents(f, rows)
                geo.verify(p, rows, v)
                geo.decode(f, len(rows) - 1, False)
                self.assertEqual(rows, geo.decode(f, len(rows)))
                other = geo.decode(compile_native(geo.moved(p)))
                geo.check_records(
                    [dict(r, cell=r["column"]) for r in rows],
                    [dict(r, cell=r["column"]) for r in other],
                    2,
                )

    def test_named(self):
        # Includes a design whose ray-intersection spokes exceed i64. Its
        # alternate correspondence must still recover the complete sketch.
        for name, p, ellipse in [*geo.ref.known(), *geo.pocket.known()]:
            with self.subTest(case=name):
                h = p["height_mm"]
                op = p["operations"][0]
                floor = op["z_interval_mm"][0]
                cut = 16 * pi if ellipse else float(geo.ref.area(op))
                v = float(geo.ref.area(p["outer"])) * h - (h - floor) * cut
                before = []
                for src in (p, geo.moved(p)):
                    k = 1 if src is p else 2
                    f = compile_native(src)
                    rows = geo.decode(f)
                    verify_parents(f, rows)
                    geo.verify(src, rows, k**3 * v)
                    before.append([dict(r, cell=r["column"]) for r in rows])
                    if OCCT:
                        step = run([EXE, "step"], f)
                        with tempfile.TemporaryDirectory() as d:
                            path = Path(d) / "shape.step"
                            path.write_bytes(step)
                            mass = np.fromstring(
                                subprocess.check_output([OCCT, path], text=True),
                                sep=" ",
                            )
                        np.testing.assert_allclose(mass[0], k**3 * v, rtol=1.0e-8)
                geo.check_records(*before, 2)

    def test_reversed_and_reclocked_source(self):
        p = geo.ref.plate(3, 4, 0, 0)
        p["operations"] = []
        curves = p["outer"]["nurbs_entities"]
        curves.reverse()
        for c in curves:
            c["controls"] = [
                [a * 4**j for a in v] for j, v in enumerate(reversed(c["controls"]))
            ]
        for src in (p, geo.moved(p)):
            f = compile_native(src)
            rows = geo.decode(f)
            verify_parents(f, rows)
            original = {c["id"]: c["controls"] for c in src["outer"]["nurbs_entities"]}
            count = 0
            for face in f["body"]["boundary_regions"]:
                if face["lineage"]["role"] != "lateral":
                    continue
                count += 1
                clock = face["metadata"]["sketch_clock"]
                a, b = map(Q, clock["endpoints"])
                lam = Q(clock["ratio"])
                self.assertGreater(a, b)
                self.assertNotEqual(lam, 1)
                wall = next(
                    r for r in rows if r["native_parent_id"] == face["region"]["parent"]
                )
                line = original[face["lineage"]["sketch_entity_id"]]
                net = np.array(wall["controls"]).reshape(
                    *(d + 1 for d in wall["degree"]), 4
                )[-1, :, 0]
                edge = [[Q(x), Q(y), Q(w)] for x, y, z, w in net]
                # Compare the original clock to the final physical wall.
                for t in (Q(0), Q(2, 7), Q(3, 5), Q(1)):
                    r = a + (b - a) * lam * t / (1 - t + lam * t)
                    x, y, w = binomial(line, r)
                    u, v, k = binomial(edge, t)
                    self.assertEqual((x * k, y * k), (u * w, v * w))
            self.assertGreater(count, 0)

    def test_invalid_revision(self):
        f = compile_native(offset())
        for key in ("body", "section", "edits", "context", "replay", "digest"):
            damaged = deepcopy(f)
            if key == "body":
                damaged["body"]["parents"][0]["controls"][0][0] += 1
            elif key == "section":
                damaged["section"]["base"] = offset(2)
            elif key == "edits":
                damaged["edits"] = [{"unsupported": True}]
            elif key == "context":
                damaged["context"] = "other"
            elif key == "replay":
                damaged["section"]["replay"]["context"] = "other"
            else:
                damaged["body_digest"] = "0" * 64
            with self.subTest(key=key):
                run([geo.EXE, "--recipe", "4096"], damaged, False)
                run([EXE, "step"], damaged, False)
        for p in (
            offset(-1),
            offset(17),
            offset(0.000001),
            dict(offset(), operations=offset()["operations"] * 2),
        ):
            run([EXE, "compile", "test"], p, False)

    def test_nonuniform_floor(self):
        for p in (
            offset(),
            geo.moved(offset()),
            offset(1.12, 8),
            geo.moved(offset(1.12, 8)),
        ):
            geo.decode(p, expect=False)  # legacy uniform policy cannot encode this
            f = compile_native(p)
            rows = geo.decode(f)
            verify_parents(f, rows)
            h = p["height_mm"]
            floor = Q(str(p["operations"][0]["z_interval_mm"][0]))
            walls = [
                r
                for r in f["body"]["boundary_regions"]
                if r["lineage"]["role"] == "pocket_wall"
            ]
            self.assertTrue(walls)
            for w in walls:
                reg = w["region"]
                self.assertEqual(Q(*reg["domain"][1][0]), floor / h)
                self.assertTrue(
                    any(
                        x["parent"] == reg["parent"]
                        and x["axis"] == 0
                        and not x["upper"]
                        and Q(*x["domain"][1][1]) == floor / h
                        for link in f["body"]["interfaces"]
                        for x in [link["first"], link["second"]]
                    )
                )
            s = Space(rows)
            self.assertEqual(len(set(d for _, d in s.spans)), 2)
            u = np.random.default_rng(4512).normal(size=(s.size, 3))

            def side(i, z):
                return response(
                    s.charts[0],
                    *s.spans[i],
                    s.coefficients(u, i),
                    np.array([[0.2, 0.6, z]]),
                    {"young_mpa": 2.0, "poisson": 0.0},
                )

            for j in range(1, rows[0]["layers"]):
                a, b = side(j - 1, 1.0), side(j, 0.0)
                np.testing.assert_allclose(a[:2], b[:2], atol=2e-12)
                if j == rows[0]["floor"]:
                    self.assertAlmostEqual(b[0][0, 2], float(floor))
                    self.assertGreater(np.linalg.norm(a[2] - b[2]), 1e-6)
                else:
                    np.testing.assert_allclose(a[2:], b[2:], atol=2e-12)

    def test_step(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "shape.step"
            for p in (geo.uncut(3, 4, 0, 0, 17), offset(0), offset(1), offset(4, 8)):
                for src in (p, geo.moved(p)):
                    with self.subTest(
                        height=src["height_mm"], cuts=len(src["operations"])
                    ):
                        step = run([EXE, "step"], compile_native(src))
                        self.assertEqual(step.count(b"MANIFOLD_SOLID_BREP("), 1)
                        if not OCCT:
                            continue
                        path.write_bytes(step)
                        vals = np.fromstring(
                            subprocess.check_output([OCCT, path], text=True), sep=" "
                        )
                        k = 1 if src is p else 2
                        h = p["height_mm"]
                        area = pi * 12
                        moment = area * h * h / 2
                        volume = area * h
                        if p["operations"]:
                            f = p["operations"][0]["z_interval_mm"][0]
                            volume = 576 * h - area * (h - f)
                            moment = (576 * h * h - area * (h * h - f * f)) / 2
                        np.testing.assert_allclose(
                            vals,
                            [
                                k**3 * volume,
                                0 if k == 1 else 11,
                                0 if k == 1 else -17,
                                k * moment / volume,
                            ],
                            rtol=1.0e-8,
                            atol=1.0e-8,
                        )

    def test_solver(self):
        with tempfile.TemporaryDirectory() as d:
            model = Path(d) / "feature.json"
            raw = run([EXE, "compile", "solve"], offset())
            model.write_bytes(raw)
            job = geo.ROOT / "docs/results/tutorial-pocket/job.json"
            out = Path(d) / "out"
            subprocess.run(
                [
                    sys.executable,
                    geo.ROOT / "scripts/solve_native.py",
                    "--engine",
                    "rust",
                    "--model",
                    model,
                    "--job",
                    job,
                    "--output",
                    out,
                    "--preparation",
                    "recipe",
                ],
                check=True,
                capture_output=True,
            )
            self.assertEqual(model.read_bytes(), raw)
            r = json.loads((out / "result.json").read_bytes())
            self.assertEqual(r["field_basis"], BASIS)
            self.assertAlmostEqual(r["reaction_force_n"][2], 576 - 12 * pi)
            self.assertAlmostEqual(r["volume_mm3"], 576 * 17 - 12 * pi * 16)
            self.assertNotIn("recipe_columns", r)
            self.assertNotIn("controls", (out / "result.json").read_text())
            rows, evaluate = view(r, model, job)
            extracted = [row for i, row in rows]
            self.assertEqual(len(extracted), r["native_sweep_spans"])
            verify_parents(json.loads(raw), extracted)
            for i, row in enumerate(extracted):
                xyz, _ = evaluate(
                    i,
                    row,
                    np.array([[0.5, 0.5, 1.0]]),
                    json.loads(job.read_bytes())["material"],
                    stresses=False,
                    point_cloud=False,
                )
                self.assertAlmostEqual(xyz[0, 2], 1 + 16 * (row["layer"]) / 3)

            if find_spec("vtk"):
                from native_result_view import export_result

                self.assertTrue(export_result(out, model, job, "rust").exists())
            with self.assertRaisesRegex(ValueError, "second sweep geometry"):
                view(dict(r, recipe_columns=extracted), model, job)
            with self.assertRaisesRegex(ValueError, "chart archive"):
                view(dict(r, recipe_sha256="corrupt"), model, job)
            model.write_bytes(run([EXE, "compile", "solve"], offset(2)))
            with self.assertRaisesRegex(ValueError, "changed"):
                view(r, model, job)
