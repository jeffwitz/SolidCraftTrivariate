"""Independent volume oracle for an aperture fillet or symmetric chamfer of the recorded stock.

Run directly for the ideal loss. Supply the accepted native operand JSON to
also integrate the actual stored polynomial contact loop, using Green's
theorem in each horizontal slice. Only the test fixture uses axis order u,v,w.
"""

import argparse
import json
from fractions import Fraction as F
from math import comb
from pathlib import Path

import mpmath as mp


def polygon(net):
    assert len({h[3] for h in net}) == 1 and net[0][3] > 0
    return [(F(h[0], h[3]), F(h[1], h[3])) for h in net]


def powers(values):
    degree = len(values) - 1
    return [
        sum((-1) ** (k - j) * comb(degree, k) * comb(k, j) * values[j] for j in range(k + 1))
        for k in range(degree + 1)
    ]


def coefficients(curve):
    return [powers(axis) for axis in zip(*curve)]


def area(rim, contact, f):
    """Signed area from the two stored polynomial loops, exactly rational."""
    area = F(0)
    for start, target in zip(rim, contact):
        blended = []
        for a, b in zip(coefficients(start), coefficients(target)):
            count = max(len(a), len(b))
            a.extend([0] * (count - len(a)))
            b.extend([0] * (count - len(b)))
            blended.append([(1 - f) * u + f * v for u, v in zip(a, b)])
        x, y = blended
        area += sum(
            (x[i] * y[j] - y[i] * x[j]) * F(j, 2 * (i + j))
            for i in range(len(x)) for j in range(1, len(x))
        )
    return area


def real(value):
    return mp.mpf(value.numerator) / value.denominator


def length(curve):
    derivatives = [[real(j * v) for j, v in enumerate(axis) if j] for axis in coefficients(curve)]
    return mp.quad(lambda t: mp.hypot(*(mp.polyval(d[::-1], t) for d in derivatives)), [0, 1])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("treated", nargs="?", type=Path)
    parser.add_argument("--radius", type=F, help="requested fillet radius in mm")
    args = parser.parse_args()
    base = json.loads(Path(__file__).with_name("rounded-spline-stock.json").read_text())
    model = json.loads(args.treated.read_text()) if args.treated else None
    upper = True
    fillet = True
    if model is not None:
        assert model["source_model"] == base
        record = model["operations"][-1]
        roles = {json.loads(face)[1] for face in record["selection"]["adjacent_design_faces"]}
        assert roles in ({"through_wall", "cap_start"}, {"through_wall", "cap_end"})
        upper = "cap_end" in roles
        operation = record["operation"]
        assert operation["kind"] in ("fillet", "chamfer")
        fillet = operation["kind"] == "fillet"
        sizes = [F(*size) for size in operation["sizes_mm"]]
        assert len(sizes) == (1 if fillet else 2) and len(set(sizes)) == 1
        radius = sizes[0]
        assert args.radius is None or args.radius == radius
    else:
        radius = args.radius if args.radius is not None else F(1, 4)
    cap_role = "cap_end" if upper else "cap_start"
    selected = {row["block"] for row in base["design_faces"] if row["lineage"]["role"] == cap_role}
    sectors = [b for b in base["blocks"] if b["id"] in selected]
    rim = []
    for sector in sectors:
        count = sector["degrees"][2] + 1
        cap = 2 * count - 1 if upper else count
        rim.append(polygon(sector["controls"][cap::2 * count]))
    assert len(rim) == 6 and all(c[-1] == rim[(i + 1) % len(rim)][0] for i, c in enumerate(rim))
    assert area(rim, rim, 0) > 0
    mp.mp.dps = 50
    assert radius > 0
    r = real(radius)
    perimeter = sum(length(c) for c in rim)
    # The parallel of a hole grows towards material. Its first area moment
    # consequently ADDS the contribution of the full turn. Connect the tiny
    # quantized endpoint tangent mismatches by signed arcs about each seam.
    if fillet:
        ideal = perimeter * r**2 * (1 - mp.pi / 4) + 2 * mp.pi * r**3 * (10 - 3 * mp.pi) / 12
    else:
        ideal = perimeter * r**2 / 2 + mp.pi * r**3 / 3
    assert mp.mpf("45.6560170741") < perimeter < mp.mpf("45.6560344744")
    print("Sharp perimeter (mm)", mp.nstr(perimeter, 20))
    print("Ideal volume loss (mm^3)", mp.nstr(ideal, 20))
    if model is None:
        return
    parents = {p["id"]: p for p in model["body"]["parents"]}
    contact = []
    for source_curve, sector in zip(rim, sectors):
        p = parents[sector["id"]]
        ns, nr, nt = p["shape"]
        count = sector["degrees"][2] + 1
        bottom, top = sector["controls"][count], sector["controls"][2 * count - 1]
        lo, hi = F(bottom[2], bottom[3]), F(top[2], top[3])
        cap_z = hi if upper else lo
        wall_contact_z = cap_z - radius if upper else cap_z + radius
        assert radius <= hi - lo
        expected_nt = 3 if radius == hi - lo else 5
        assert nr == 2 and nt == expected_nt and p["degrees"] == [ns - 1, 1, 2]
        # Check the profile shape and both physical contacts in each stored column.
        columns = [p["controls"][nr * nt * i + nt:nr * nt * (i + 1)] for i in range(ns)]
        if not upper:
            columns = [column[::-1] for column in columns]
        for column in columns:
            foot, middle, cap = column[-3:]
            assert F(foot[2], foot[3]) == wall_contact_z
            assert F(cap[2], cap[3]) == cap_z
            if fillet:
                assert 2 * foot[3] == 2 * middle[3] == cap[3]
                assert foot[:2] == middle[:2] and F(middle[2], middle[3]) == cap_z
            else:
                assert foot[3] == middle[3] == cap[3]
                assert all(2 * m == a + b for a, m, b in zip(foot, middle, cap))
        stored_rim = polygon([c[-3] for c in columns])
        for a, b in zip(coefficients(source_curve), coefficients(stored_rim)):
            n = max(len(a), len(b))
            assert a + [0] * (n - len(a)) == b + [0] * (n - len(b))
        contact.append(polygon([c[-1] for c in columns]))
    assert all(c[-1] == contact[(i + 1) % len(contact)][0] for i, c in enumerate(contact))
    # Area of the hole at a fraction f is quadratic in f by Green's theorem.
    # Integrate each power over the circle or straight meridian height law.
    base_area = area(rim, contact, 0)
    half = area(rim, contact, F(1, 2)) - base_area
    full = area(rim, contact, 1) - base_area
    linear = 4 * half - full
    quadratic = full - linear
    if fillet:
        actual = r * (real(linear) * (1 - mp.pi / 4)
                      + real(quadratic) * (mp.mpf(5) / 3 - mp.pi / 2))
    else:
        actual = r * (real(linear) / 2 + real(quadratic) / 3)
    print("Stored-profile volume loss (mm^3)", mp.nstr(actual, 20))
    print("Absolute deviation (mm^3)", mp.nstr(abs(actual - ideal), 20))


if __name__ == "__main__":
    main()
