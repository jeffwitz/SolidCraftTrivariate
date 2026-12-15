"""An extruded wedge notch in a rectangular prism, two partial joins."""

from copy import deepcopy
import json
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest
import numpy as np

root = Path(__file__).resolve().parents[1] / "scripts/experiments"
sys.path[:0] = [str(root.parent), str(root), str(root / "compact_pocket")]
from tip_transition import change  # noqa: E402
from affine_space import prepare, rule, basis  # noqa: E402


def wedge(axis, reverse, scale, shift, extent=1):
    unit = [[0, 1], [1, 1]]

    def region(name, k, s):
        return dict(parent=name, axis=k, upper=bool(s), domain=[unit, unit])

    body = dict(
        schema="native_nurbs_body_v1",
        parents=[],
        interfaces=[],
        boundary_regions=[],
        embedded_edges=[],
    )
    for part, name in enumerate(("lower", "upper", "wide")):
        m = 5 if part == 2 else 2
        controls = []
        for i in range(4):
            u = 3 - i if reverse else i
            for j in range(m):
                x, y = [
                    (u, [-10, u - 3][j] if j < 2 else 0),
                    (u, [3 - u, 10][j] if j < 2 else 0),
                    (3 + extent * u, 5 * (j - 2)),
                ][part]
                for z in [0, 4]:
                    xyz = [(-x if reverse else x), y, z]
                    controls.append(
                        [scale * v + shift for v in xyz[axis:] + xyz[:axis]] + [1]
                    )
        degree = [3, 2 if part == 2 else 1, 1]
        knots = [
            [[0, 1]] * (d + 1)
            + ([[1, 2]] * 2 if part == 2 and k == 1 else [])
            + [[1, 1]] * (d + 1)
            for k, d in enumerate(degree)
        ]
        body["parents"].append(
            dict(
                id=name, shape=[4, m, 2], controls=controls, degrees=degree, knots=knots
            )
        )
        join = reverse if part == 2 else not reverse
        for k in range(3):
            for side in range(2):
                if k == 0 and side == join:
                    continue
                body["boundary_regions"].append(
                    dict(
                        feature="surface",
                        lineage={"operation_id": "wedge", "role": "lateral"},
                        metadata={},
                        region=region(name, k, side),
                    )
                )
        if part < 2:
            dest = region("wide", 0, reverse)
            dest["domain"][0] = [unit[0], [1, 2]] if not part else [[1, 2], unit[1]]
            body["interfaces"].append(
                dict(
                    first=region(name, 0, join),
                    second=dest,
                    orientation=dict(swap=False, flip_first=False, flip_second=False),
                )
            )
    return body


class Transition(unittest.TestCase):
    def test_seeded(self):
        rng = random.Random(8780)
        for i in range(50):
            scale = rng.randint(1, 30)
            extent = rng.randint(1, 20)
            body = wedge(i % 3, i % 2 == 0, scale, rng.randint(-1000, 1000), extent)
            before = deepcopy(body)
            new = change(body)
            self.assertEqual(body, before)
            if "TIP_AUDIT" in os.environ:
                with tempfile.TemporaryDirectory() as d:
                    files = [Path(d) / name for name in ("source", "trial")]
                    for path, b in zip(files, [body, new]):
                        path.write_text(json.dumps(dict(body=b)))
                    subprocess.run(
                        [os.environ["TIP_AUDIT"], *files],
                        stdout=subprocess.DEVNULL,
                        check=True,
                    )
            total = 0
            points, weights = rule(6, 3)
            for p in new["parents"]:
                cuts = [0, 0.5, 1] if p["id"] == "wide" else [0, 1]
                for lo, hi in zip(cuts, cuts[1:]):
                    c = dict(domain=[[0, 1], [lo, hi], [0, 1]])
                    prepare(p, c)
                    det = np.linalg.det(basis(c, points)[2])
                    self.assertTrue(np.all(det > 0))
                    total += det @ weights
            self.assertAlmostEqual(
                total / scale**3, ((3 + 3 * extent) * 20 - 3 * 3) * 4, places=8
            )

    def test_refusals(self):
        for key in ("landmark", "orientation", "top"):
            b = wedge(0, False, 1, 0)
            if key == "landmark":
                b["embedded_edges"].append({})
            if key == "orientation":
                b["interfaces"][0]["orientation"]["swap"] = True
            if key == "top":
                b["parents"][-1]["controls"][-1][2] += 1
            prev = deepcopy(b)
            with self.assertRaises(ValueError):
                change(b)
            self.assertEqual(b, prev)
