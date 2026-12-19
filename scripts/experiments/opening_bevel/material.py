"""Independent numerical volume difference and ideal parallel-strip diagnostic."""

from itertools import product
import json
from math import fsum, pi
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import BSpline
from affine_space import prepare
from physical_grid import gauss, evaluate_rule
from run import INPUT, require

BEFORE = "64a38bb01fa67c2da6517b81360361959d0a5316b2637506dc2607e2a2af6e81"


def length(profile):
    total = 0.0
    for e in profile["nurbs_entities"]:
        h = np.array(e["controls"], float)
        if np.ptp(h[:, -1]) != 0:
            raise ValueError("non-polynomial sketch")
        curve = BSpline(e["knots"], h[:, :2] / h[:, 2:], e["degree"]).derivative()
        total += quad(lambda x: np.linalg.norm(curve(x)), min(curve.t), max(curve.t))[0]
    return total


def volume(body, q):
    rule = [gauss(1, q)] * 3
    values = []
    for p in body["parents"]:
        axes = [np.unique([n / d for n, d in axis]) for axis in p["knots"]]
        for domain in product(*[list(zip(a, a[1:])) for a in axes]):
            c = dict(domain=domain)
            prepare(p, c, minimum=1)
            _, w = evaluate_rule(
                c, np.array(c["field_degrees"]), np.array(c["field_xyz"]), rule, None
            )
            values.append(w.sum())
    return fsum(values)


def main():
    old = json.loads(require("before.json", BEFORE))
    new = json.loads(require("feature.json", INPUT))
    if old["section"] != new["section"] or old["edits"] != new["edits"][:-1]:
        raise ValueError("not the same original part")
    op = new["edits"][-1]["operation"]
    if op["kind"] != "chamfer" or op["setback_first_mm"] != op["setback_second_mm"]:
        raise ValueError("expected equal setbacks")
    n, d = op["setback_first_mm"]
    a = n / d
    perimeter = length(new["edits"][0]["request"]["profile"])
    ref = perimeter * a * a / 2 + pi * a**3 / 3
    report = dict(length_mm=perimeter, ideal_mm3=ref, orders=[])
    for q in (10, 16):
        x, y = [volume(doc["body"], q) for doc in (old, new)]
        report["orders"].append(
            dict(q=q, before=x, after=y, removed=x - y, delta_from_ideal=x - y - ref)
        )
    Path("material.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
