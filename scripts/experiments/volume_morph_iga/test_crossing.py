"""Integration replay. Requires the example files in the current folder."""

import unittest
from pathlib import Path
import numpy as np
import affine_space as af
from check_layers import readback
from crossing import example
from offset_layers import build


@unittest.skipUnless(Path("auto.json").exists(), "needs the retiled crossing")
class Crossing(unittest.TestCase):
    def test_transform(self):
        src, pairs, walls, job, base = example(0.8)
        self.assertEqual(base[-1]["wall_pairs"], 275)
        self.assertEqual(base[-1]["new_c1"], 802)
        # Original physical ends, not any intermediate guides, are constraints.
        for i, k in base[4].items():
            for s in (0, 1):
                j = base[3][i][-1 if s else 0]
                t = np.insert(af.rule(4, 2)[0], k, s, axis=1)
                np.testing.assert_allclose(
                    af.basis(base[0][j], t, positions_only=True),
                    af.basis(src[i], t, positions_only=True),
                    rtol=0,
                    atol=1e-10,
                )

        def move(x):
            return np.roll(x, 1, axis=1) * 2 + [4, -6, 8]

        for c in src:
            c["field_xyz"] = move(c["field_xyz"]).tolist()
        other = build(src, pairs, walls, 1.6)
        self.assertEqual(other[4:], base[4:])

        def net(result):
            return np.vstack([c["field_xyz"] for c in result[0]])

        np.testing.assert_allclose(
            net(other),
            move(net(base)),
            atol=1e-9 * np.ptp(other[2], axis=0).max(),
            rtol=0,
        )
        readback(pairs, other)


if __name__ == "__main__":
    unittest.main()
