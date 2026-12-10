import json
from pathlib import Path
import unittest
import numpy as np
from solve_fillet import certify, detect_rails, make_cells, rules, topology

FEATURE = (
    Path(__file__).resolve().parents[3]
    / "docs/reviews/compact-pocket-fillet-rails/native-feature.json"
)


class FilletReception(unittest.TestCase):
    def test_stricter_than_sampling(self):
        # Bernstein net of s+t over a cube with one longitudinal rail.
        net = np.fromfunction(lambda i, j, k: i + j, (2, 2, 2), dtype=int)
        rails = detect_rails(net)
        self.assertEqual(len(rails), 1)
        self.assertEqual(certify(net, rails), 0)
        with self.assertRaises(ValueError):
            certify(net, [])
        sign_flip = net.copy()
        sign_flip[1, 1, :] = -5
        with self.assertRaises(ValueError):
            certify(sign_flip, rails)

    def test_duffy_volume_and_centroid(self):
        for rails in [
            [((0, 0), (1, 0))],
            [((1, 1), (2, 1))],
            [((0, i), (1, j)) for i in [0, 1] for j in [0, 1]],
        ]:
            total = 0.0
            moment = np.zeros(3)
            for x, w in rules(rails, 6):
                total += sum(w)
                moment += w @ x
            np.testing.assert_allclose(total, 1)
            np.testing.assert_allclose(moment, 0.5)

    def test_disagreeing_traces(self):
        b = json.loads(FEATURE.read_bytes())["body"]
        cells = make_cells(b)
        ids, checks = topology(b, cells)
        self.assertEqual(checks, 16)
        self.assertEqual(len(set(x for m in ids.values() for x in m.flat)), 171)
        cells[-1].h[1, 0, 0, 0] += 1
        with self.assertRaises(ValueError):
            topology(b, cells)


if __name__ == "__main__":
    unittest.main()
