"""Independent polynomial holes, transformed copies and local loading."""

import unittest
from copy import deepcopy
import numpy as np
from scipy.interpolate import BSpline
from history import Design, parse, fixture
from space import Space, grid
from audit_sector import boundaries, contacts, witness
from elastic_turn import loaded
from replay_sector import PROBE, MAT


def arc(points):
    return BSpline([0.0] * 4 + [1.0] * 4, np.array(points), 3)


def generate(rng):
    a, b = rng.uniform(3, 5, 2)
    center = rng.uniform(12, 16)
    angles = np.deg2rad([210, 90, -30])
    p = np.column_stack([np.cos(angles), np.sin(angles)])
    t = np.column_stack([np.sin(angles), -np.cos(angles)]) * (4 / 3) * np.tan(np.pi / 6)
    side = []
    for i in range(3):
        j = (i + 1) % 3
        side.append(
            arc(np.array([p[i], p[i] + t[i], p[j] - t[j], p[j]]) * [a, b] + [0, center])
        )
    # Two opposed parabolas. Linear X, hence analytic independent depth.
    width = a * rng.uniform(1.7, 2.1)
    bore = []
    for sign in (1, -1):
        X = sign * np.linspace(-width, width, 4)
        Y = 14 + sign * np.array([0, 4, 4, 0])
        bore.append(arc(np.column_stack([X, Y])))
    return Design(
        side,
        bore,
        np.array([[-20, 20], [0, 30], [0, 30]]),
        22.0,
        0.125,
        1.0,
        np.zeros(3),
        np.eye(3),
    )


def transform(d, scale):
    m = deepcopy(d)
    for c in m.side + m.bore:
        c.c *= scale
    m.origin = np.roll(m.origin, 1) * scale + [2.0, -3.0, 5.0]
    m.axes = np.roll(m.axes, 1, axis=1)
    m.box = m.box * scale
    m.depth *= scale
    m.radius *= scale
    m.bevel *= scale
    return m


def check_map(s):
    x = np.linspace(0, 1, 29)
    t = [x, np.linspace(0, 1, 8), [0, s.cut / 2, s.cut, 0.5, 1.0]]
    J = np.stack([grid(s, t, deriv=i) for i in range(3)], axis=-1)
    return np.linalg.det(J).min()


class Turns(unittest.TestCase):
    def test_seed(self):
        rng = np.random.default_rng(815)
        for _ in range(50):
            d = generate(rng)
            scale = rng.uniform(0.25, 4)
            s = Space(d, 0.8, 8, 5, 2)
            z = Space(transform(d, scale), 0.8 * scale, 8, 5, 2)
            self.assertGreater(check_map(s), 0)
            self.assertGreater(check_map(z), 0)
            np.testing.assert_allclose(
                z.ctrl, np.roll(s.ctrl, 1, axis=1) * scale + [2, -3, 5], atol=1e-10
            )
            X = grid(s, [np.linspace(0, 1, 51), np.linspace(0, 1, 21), [1.0]])
            w = d.bore[1].c[0, 0]
            np.testing.assert_allclose(
                X[..., 1], 11 + 3 * (X[..., 0] / w) ** 2, atol=0.01
            )

    def test_history(self):
        d = parse(*fixture())
        s = Space(d, 1.0)
        self.assertLess(max(boundaries(s).values()), 0.001)
        self.assertGreater(min(witness(s, PROBE)["knot_gaps"]), 0.0)
        z = Space(transform(d, 2.0), 2.0)
        np.testing.assert_allclose(
            z.ctrl, np.roll(s.ctrl, 1, axis=1) * 2 + [2, -3, 5], atol=1e-10
        )
        self.assertGreater(check_map(z), 0.0)
        self.assertEqual(s.crease_end, 0.375)
        # Changing the other Boolean must change the terminating surface only.
        for c in d.bore:
            c.c[:, 1] += 1
        other = Space(d, 1.0)
        np.testing.assert_allclose(
            other.xyz[:, :, -1] - s.xyz[:, :, -1],
            np.broadcast_to([0, 1, 0], s.xyz[:, :, -1].shape),
            atol=1e-10,
        )

    def test_load(self):
        d = generate(np.random.default_rng(4))
        s = Space(d, 0.8, 4, 4, 1)
        U, m = loaded(s, 5, MAT)
        self.assertGreater(m["energy"], 0)
        self.assertLess(contacts(s, U, MAT)["smooth"], 1e-8)
        # Control displacements that are affine in physical space reproduce constant stress even at a crease.
        affine = s.ctrl @ np.diag([0.01, -0.02, 0.03])
        self.assertLess(max(contacts(s, affine, MAT).values()), 1e-7)

    def test_refusals(self):
        for case in range(6):
            section, edits = fixture()
            if case == 0:
                edits[0]["request"]["depth"]["numerator"] = "1"
            if case == 1:
                edits[-1]["wall_feature"] = "unrelated"
            if case == 2:
                edits.append(edits[-1])
            if case == 3:
                edits[0]["request"]["profile"]["nurbs_entities"][0]["controls"][0][
                    0
                ] += 1
            if case == 4:
                edits[1]["operation"]["radius_mm"] = [100, 1]
            old = deepcopy((section, edits))
            with self.assertRaises(ValueError):
                Space(parse(section, edits), 0.0 if case == 5 else 1.0)
            self.assertEqual((section, edits), old)


if __name__ == "__main__":
    unittest.main()
