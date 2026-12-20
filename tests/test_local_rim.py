"""Locality and independent material checks on the canonical native lattice."""

from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
import json
from math import comb, pi
import os
from pathlib import Path
import random
import subprocess
import tempfile
import unittest
import numpy as np
import test_recipe_sweep as geo

BIN = Path(os.getenv("SCT_RIM_BIN", geo.EXE.parent))
EXE = BIN / "compiled_sweep"
FULL = os.getenv("SCT_RIM_FULL") == "1"
OCCT = os.getenv("SCT_SWEEP_OCCT")


def native(obj, *args, refuse=None):
    p = subprocess.run(
        [EXE, *args], input=json.dumps(obj).encode(), capture_output=True
    )
    if refuse is not None:
        assert (
            p.returncode
            and not p.stdout
            and refuse in p.stderr
            and b"panicked" not in p.stderr
        ), p.stderr
        return None
    assert p.returncode == 0 and p.stdout, p.stderr
    return p.stdout if args[0] == "step" else json.loads(p.stdout)


def treat(bare, kind, n=1, d=1, **kw):
    return native(
        bare,
        "rim",
        bare["section"]["base"]["operations"][0]["id"],
        kind,
        str(n),
        str(d),
        **kw,
    )


def cases():
    rng = random.Random(741605)
    for i in range(56):
        r = rng.choice([3, 4])
        x, y = [rng.choice([-1, 0, 1]) for _ in range(2)]
        h = rng.choice([8, 10, 12])
        a, b = [rng.choice([11, 12, 13]) for _ in range(2)]
        f = rng.choice([1, 2, 3]) * h / 4 if i % 2 else 0
        p = geo.ref.plate(r, r, x, y)
        p["height_mm"] = h
        p["operations"][0]["z_interval_mm"] = [f, h]
        # Retain exactly the rectangles probed in development (adjacent
        # curves originally aliased their endpoints; the integer scale was
        # applied twice). Name their actual bounds and allocate fresh points.
        bounds = {11: (-11, 10), 12: (-12, 12), 13: (-15, 14)}
        u, v = bounds[a]
        w, t = bounds[b]
        for curve in p["outer"]["nurbs_entities"]:
            curve["controls"] = [
                [u if x < 0 else v, w if y < 0 else t, k]
                for x, y, k in curve["controls"]
            ]
        area = (v - u) * (t - w)
        assert area == geo.ref.area(p["outer"])
        yield i, p, r, area


def named():
    for name, r, x, h, f in [
        ("hole", 4, 0, 8, 0),
        ("pocket", 3, 1, 12, 3),
        ("deep", 4, 0, 17, 1),
    ]:
        p = geo.ref.plate(r, r, x, 0)
        p["height_mm"] = h
        p["operations"][0]["z_interval_mm"] = [f, h]
        yield name, p, r, 576
    path = geo.ROOT / "tests/references/embedded_perforated_plate.recipe.json"
    yield "historical", json.loads(path.read_text()), 5, 1600


def expected(p, r, area, kind, s):
    # Radius increase at depth t: s-t or s-sqrt(2st-t²), t in [0,s].
    f, h = p["operations"][0]["z_interval_mm"]
    m1, m2 = (1 - pi / 4, 5 / 3 - pi / 2) if kind == "fillet" else (1 / 2, 1 / 3)
    removed = pi * s**2 * (2 * r * m1 + s * m2)
    return area * h - pi * r * r * (h - f) - removed, area - pi * (r + s) ** 2


def cube(p):
    return np.array(p["controls"]).reshape(*p["shape"], 4)


def local(before, after, kind):
    old, new = (f["body"] for f in (before, after))
    walls = {
        b["region"]["parent"]: b
        for b in old["boundary_regions"]
        if b["lineage"]["role"] in ("pocket_wall", "through_wall")
    }
    assert walls
    parents = {p["id"]: p for p in new["parents"]}
    for a in old["parents"]:
        b = parents.pop(a["id"])
        if a["id"] not in walls:
            assert a == b
            continue
        assert a["degrees"] == b["degrees"] and a["knots"][:2] == b["knots"][:2]
        z = a["knots"][2]
        assert b["knots"][2] == z[:-3] + [z[-4]]
        np.testing.assert_array_equal(cube(a)[:, :, :-2], cube(b))
    for link in old["interfaces"]:
        if all(link[k]["parent"] not in walls for k in ("first", "second")):
            assert link in new["interfaces"]
    assert len(parents) == (5 if kind == "fillet" else 2) * len(walls)
    for f in old["boundary_regions"]:
        if f["region"]["parent"] not in walls or f["feature"] == "start":
            assert f in new["boundary_regions"]
    lip = [
        f for f in new["boundary_regions"] if f["feature"] == "feature/bore/upper_rim"
    ]
    assert len(lip) == 2 * len(walls)
    for f in lip:
        assert f["lineage"]["role"] == "cap_" + kind
        assert f["metadata"]["source_wall"] == "feature/bore/wall"
        assert any(
            f["metadata"]["source_operation"] == a["lineage"]["operation_id"]
            and f["lineage"]["sketch_entity_id"] == a["lineage"]["sketch_entity_id"]
            and f["metadata"]["sketch_clock"] == a["metadata"]["sketch_clock"]
            for a in walls.values()
        )
    return len(walls)


def contacts(feature, recipe, radius, kind, d=1):
    # Independent implicit surface test, not a few floating-point probes.
    # The source fixtures start at the positive x extremum of the bore.
    # Scale the coordinates by d, so all arithmetic is on integers.
    x, y, w = recipe["operations"][0]["nurbs_entities"][0]["controls"][0]
    assert w == 1
    cx, cy = x - radius, y
    z = recipe["height_mm"]
    parents = {p["id"]: p for p in feature["body"]["parents"]}
    roll = kind == "fillet"

    def basis(n):
        # Degree at most 4n after substitution into the implicit quartic.
        m = 4 * n
        return np.array(
            [
                [comb(n, k) * j**k * (m - j) ** (n - k) for k in range(n + 1)]
                for j in range(m + 1)
            ],
            object,
        )

    count = [0, 0]
    for face in feature["body"]["boundary_regions"]:
        if face["lineage"]["role"] != "cap_" + kind:
            continue
        side = face["region"]
        rails = face["metadata"]["contact_rails"]
        assert rails["cap"] == "end" and rails["wall"] == "below"
        top = rails["on_this_face"] == "cap"
        count[top] += 1
        h = np.take(
            cube(parents[side["parent"]]).astype(object),
            -int(side["upper"]),
            side["axis"],
        )
        if side["axis"] == 2:
            h = h.swapaxes(0, 1)
        n, m, _ = h.shape
        a, b = basis(n - 1), basis(m - 1)
        X, Y, Z, W = (a @ c @ b.T for c in h.transpose(2, 0, 1))
        rho2 = d * d * ((X - cx * W) ** 2 + (Y - cy * W) ** 2)
        depth = d * (z * W - Z)
        R = (d * radius + 1) * W
        error = (
            (rho2 + R**2 + (depth - W) ** 2 - W**2) ** 2 - 4 * R**2 * rho2
            if roll
            else rho2 - (R - depth) ** 2
        )
        assert not np.any(error)
        # Exact contact curves and endpoint jets on the two physical supports.
        assert not np.any(depth[:, -int(top)] - int(not top) * W[:, -int(top)])
        if roll:
            if top:
                assert not np.any(h[:, -2, 2] - z * h[:, -2, 3])
            else:
                # The transverse tangent at the wall must be vertical.
                assert np.array_equal(
                    h[:, 0, :2] * h[:, 1, 3:], h[:, 1, :2] * h[:, 0, 3:]
                )
    assert count[0] and count[0] == count[1]


def integrate(body):
    # The native interior station multiplicity is the axial degree. Slice
    # the lattice independently, without using Rust extraction or the driver.
    x, w = np.polynomial.legendre.leggauss(12)
    volume = 0.0
    for a in body["parents"]:
        h = cube(a).astype(float)
        p = a["degrees"][2]
        for j in range(0, h.shape[2] - 1, p):
            jac = geo.ref.jacobian(h[:, :, j : j + p + 1], (x + 1) / 2)
            volume += np.einsum("ijk,i,j,k", np.linalg.det(jac), w, w, w) / 8
    return volume


def moved_equal(a, b):
    for old, new in zip(a["body"]["parents"], b["body"]["parents"], strict=True):
        assert {k: v for k, v in old.items() if k != "controls"} == {
            k: v for k, v in new.items() if k != "controls"
        }
        # Allow integer lattice renormalisation by one common gauge.
        first = old["controls"][0][3]
        second = new["controls"][0][3]
        for (x, y, z, w), q in zip(old["controls"], new["controls"], strict=True):
            assert [v * first for v in q] == [
                v * second for v in [11 * w - 2 * y, 2 * x - 17 * w, 2 * z, w]
            ]


def check_case(case):
    key, p, r, a = case
    before = native(p, "compile", "local")
    moved = native(geo.moved(p), "compile", "local")
    ok = []
    for op in ("chamfer", "fillet"):
        if (key, op) == (8, "fillet"):
            # Keep the first rejection from the seeded support probe.
            for body, scale in [(before, 1), (moved, 2)]:
                treat(body, op, scale, refuse=b"closed-cell regularity not proved")
            continue
        first, second = treat(before, op), treat(moved, op, 2)
        moved_equal(first, second)
        v, _ = expected(p, r, a, op, 1)
        for start, end, k in [(before, first, 1), (moved, second, 2)]:
            local(start, end, op)
            if k == 1:
                contacts(end, p, r, op)
                np.testing.assert_allclose(integrate(end["body"]), v, rtol=1.0e-9)
            if isinstance(key, str):
                assert native(end, "unrim", "bore") == start
                if OCCT:
                    with tempfile.TemporaryDirectory() as d:
                        step = Path(d) / "native.step"
                        step.write_bytes(native(end, "step"))
                        mass = np.fromstring(
                            subprocess.check_output([OCCT, step], text=True), sep=" "
                        )
                    np.testing.assert_allclose(mass[0], k**3 * v, rtol=1.0e-8)
        ok.append(op)
    return ok


@unittest.skipUnless(EXE.exists(), "build compiled_sweep")
class Rim(unittest.TestCase):
    def test_seeded(self):
        items = [x for x in cases() if FULL or x[0] in (0, 1, 8)]
        with ThreadPoolExecutor(max_workers=4) as pool:
            found = list(pool.map(check_case, items))
        if FULL:
            self.assertGreaterEqual(sum(len(x) == 2 for x in found), 50)

    def test_named(self):
        for row in named():
            with self.subTest(case=row[0]):
                check_case(row)

    def test_small(self):
        for name, p, r, a in named():
            if not FULL and name not in ("hole", "historical"):
                continue
            for src, k in [(p, 1), (geo.moved(p), 2)]:
                bare = native(src, "compile", "test")
                for op in ("fillet", "chamfer"):
                    for d in (2, 4):
                        fails = (
                            op == "fillet"
                            and (d == 4 or name in ("deep", "historical"))
                        ) or (op == "chamfer" and d == 4 and name == "historical")
                        if fails:
                            treat(
                                bare,
                                op,
                                k,
                                d,
                                refuse=b"closed-cell regularity not proved",
                            )
                        else:
                            end = treat(bare, op, k, d)
                            local(bare, end, op)
                            if k == 1:
                                contacts(end, p, r, op, d)
                            np.testing.assert_allclose(
                                integrate(end["body"]),
                                k**3 * expected(p, r, a, op, 1 / d)[0],
                                rtol=1.0e-9,
                            )

    def test_refusals(self):
        p = geo.ref.plate(3, 4, 0, 0)
        for src in (p, geo.moved(p)):
            base = native(src, "compile", "test")
            treat(base, "fillet", refuse=b"rational circle")
        p = next(named())[1]
        base = native(p, "compile", "test")
        for kind in ("fillet", "chamfer"):
            treat(base, kind, 2, refuse=b"exceeds local support")
        cap = treat(base, "fillet")
        for key in ("body", "section"):
            forged = deepcopy(cap)
            forged[key] = base[key]
            native(forged, "step", refuse=b"mismatch")
        bad = deepcopy(cap)
        bad["section"]["caps"] *= 2
        native(bad, "step", refuse=b"mismatch")
