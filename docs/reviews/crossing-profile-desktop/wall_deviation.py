"""Audit the lateral sides of the actual desktop rectangle B from rational face nets."""
import argparse
import itertools
import json
from fractions import Fraction
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("body", type=Path)
    args = parser.parse_args()
    body = json.loads(args.body.read_text())
    parents = {p["id"]: p for p in body["parents"]}
    rows = []
    for boundary in body["boundary_regions"]:
        meta = boundary["metadata"]
        if meta.get("construction") != "shared_rational_circular_contact":
            continue
        r = boundary["region"]
        parent = parents[r["parent"]]
        shape = parent["shape"]
        coords = list(itertools.product(*(range(n) for n in shape)))
        face = [h for ijk, h in zip(coords, parent["controls"])
                if ijk[r["axis"]] == (shape[r["axis"]]-1 if r["upper"] else 0)]
        assert all(h[3] > 0 for h in face)
        ys = [Fraction(h[1], h[3]) for h in face]
        plane = min((Fraction(7, 2), Fraction(9, 2)), key=lambda y: abs(y-ys[0]))
        # The positive rational Bernstein basis is a partition of unity.
        bound = max(abs(y-plane) for y in ys)
        stated = Fraction(meta["trim_error_upper_mm"])
        assert bound <= stated, (r, bound, stated)
        endpoints = [Fraction(h[1], h[3]) for ijk, h in zip(coords, parent["controls"])
                     if ijk[r["axis"]] == (shape[r["axis"]]-1 if r["upper"] else 0)
                     and all(i in (0, n-1) for i,n in zip(ijk, shape))]
        measured = max(abs(y-plane) for y in endpoints)
        rows.append((measured, bound, stated))
    assert rows
    print(json.dumps({"faces":len(rows),
                      "max_corner_deviation_mm":float(max(row[0] for row in rows)),
                      "control_hull_bound_mm":float(max(row[1] for row in rows)),
                      "reported_upper_mm":float(max(row[2] for row in rows)),
                      "both_requested_planes_mm":[3.5, 4.5]}, indent=2))


if __name__ == "__main__":
    main()
