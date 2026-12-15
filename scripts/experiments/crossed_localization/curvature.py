"""One-sided planar curvature of the requested profile and realized cut."""

import json
from fractions import Fraction
from math import hypot
import numpy as np
from numpy.polynomial import Polynomial
from profiles import A, wall


def curvature_controls(c):
    # All weights are constant here. Difference before conversion so the
    # last, very short, control leg is resolved without cancellation.
    assert len(c) == 4 and np.ptp(c[:, 2]) == 0
    assert np.max(np.abs(c)) < 2**53 and np.all(c == np.round(c))
    q = c.astype(np.int64)
    d = np.diff(q[:, :2], axis=0)
    # Check endpoints with rational arithmetic through the last square root.
    for i, dd in [(0, d[1] - d[0]), (2, d[2] - d[1])]:
        v = [Fraction(3 * int(x), int(q[0, 2])) for x in d[i]]
        a = [Fraction(6 * int(x), int(q[0, 2])) for x in dd]
        k = abs(float(v[0] * a[1] - v[1] * a[0])) / float(v[0] ** 2 + v[1] ** 2) ** 1.5
        yield [*list(q[0 if i == 0 else -1, :2] / q[0, 2]), k]
    t = Polynomial([0, 1])
    vx, vz = [
        3 * (r * (1 - t) ** 2 + 2 * s * t * (1 - t) + u * t * t) / q[0, 2]
        for r, s, u in d.T
    ]
    speed2 = vx**2 + vz**2
    cross = vx * vz.deriv() - vz * vx.deriv()
    roots = (2 * cross.deriv() * speed2 - 3 * cross * speed2.deriv()).roots()
    for r in roots:
        if abs(r.imag) < 1e-10 and 0 < r.real < 1:
            # Evaluate near endpoints in Bernstein form.
            z = r.real
            h = np.array(
                [(1 - z) ** 3, 3 * z * (1 - z) ** 2, 3 * z * z * (1 - z), z**3]
            )
            x = h @ q[:, :2] / q[0, 2]
            v = 3 * (np.array([(1 - z) ** 2, 2 * z * (1 - z), z * z]) @ d) / q[0, 2]
            a = 6 * (np.array([1 - z, z]) @ np.diff(d, axis=0)) / q[0, 2]
            yield [*x, abs(v[0] * a[1] - v[1] * a[0]) / hypot(*v) ** 3]


def extrema():
    profile = json.loads((A / "feature.json").read_text())["edits"][0]["request"][
        "profile"
    ]
    sketch = []
    for entity in profile["nurbs_entities"]:
        sketch.extend(curvature_controls(np.array(entity["controls"])))
    native = []
    for b, a, z in wall():
        # Fully extracted cubic controls on this input.
        k = np.searchsorted(b.t, min(a, z), side="right") - 1
        assert np.all(b.t[k - 2 : k + 1] == min(a, z)) and np.all(
            b.t[k + 1 : k + 4] == max(a, z)
        )
        native.extend(curvature_controls(b.c[k - 3 : k + 1]))

    def top(rows, n):
        return sorted(rows, key=lambda x: -x[2])[:n]

    return dict(sketch=top(sketch, 3), native=top(native, 6))


if __name__ == "__main__":
    print(json.dumps(extrema(), indent=2))
