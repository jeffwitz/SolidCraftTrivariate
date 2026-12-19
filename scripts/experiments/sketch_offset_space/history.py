"""Read design inputs only. No material charts, old supports or output body."""

from dataclasses import dataclass
import json
from zipfile import ZipFile
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline, PPoly


def require(ok, message):
    if not ok:
        raise ValueError(message)


def curve(entity, degree):
    h = np.array(entity["controls"], float)
    require(
        entity["degree"] == degree
        and entity["knots"] == [0] * (degree + 1) + [1] * (degree + 1)
        and h.shape == (degree + 1, 3),
        "not one Bezier span",
    )
    require(np.ptp(h[:, 2]) == 0 and h[0, 2] > 0, "polynomial curves only")
    return BSpline(entity["knots"], h[:, :2] / h[:, 2:], degree)


def loop(profile, degree):
    arcs = [curve(e, degree) for e in profile["nurbs_entities"]]
    require(
        arcs
        and all(
            np.array_equal(a(1.0), b(0.0)) for a, b in zip(arcs, arcs[1:] + arcs[:1])
        ),
        "open loop",
    )
    return arcs


def roots(c, axis, derivative=0):
    f = PPoly.from_spline((c.t, c.c[:, axis], c.k)).derivative(derivative)
    t = f.roots(extrapolate=False)
    require(np.isfinite(t).all(), "flat graph")
    return np.unique(t[(t > 0) & (t < 1)])


def extrema(arcs, axis=0):
    nodes = [
        (float(c(t)[axis]), i, t)
        for i, c in enumerate(arcs)
        for t in (0.0, *roots(c, axis, 1))
    ]
    return min(nodes), max(nodes)


@dataclass
class Design:
    side: list
    bore: list
    box: np.ndarray
    depth: float
    bevel: float
    radius: float
    origin: np.ndarray
    axes: np.ndarray

    def world(self, points):
        return self.origin + points @ self.axes


def parse(section, edits):
    base = section["base"]
    require(
        not section.get("caps") and not section.get("treatments"),
        "unexpected base treatment",
    )
    height = base["height_mm"]
    (hole,) = base["operations"]
    require(
        hole["operation"] == "remove" and hole["z_interval_mm"] == [0, height],
        "through subtraction required",
    )
    cut, *treatments = edits
    require(cut["kind"] == "transverse_profile_cut", "missing second Boolean")
    request = cut["request"]
    require(request["direction"] == "into_material", "cut direction")

    def scalar(q):
        return int(q["numerator"]) / int(q["denominator"])

    origin, u, v, n = [
        np.array(list(map(scalar, request["frame"][key])))
        for key in ("origin", "x_axis", "y_axis", "normal")
    ]
    axes = np.stack([u, -n, v])
    require(
        np.allclose(axes @ axes.T, np.eye(3))
        and np.allclose(np.cross(u, v), n)
        and np.array_equal(v, [0, 0, 1]),
        "unsupported frame",
    )

    def local(q):
        return (np.column_stack([q, np.zeros(len(q))]) - origin) @ axes[:2].T

    rect = local(np.array([c.c[0] for c in loop(base["outer"], 1)]))
    box = np.array(
        [
            *np.stack([rect.min(0), rect.max(0)], axis=1),
            [-origin[2], height - origin[2]],
        ]
    )
    require(
        len(rect) == 4
        and np.allclose(box[1, 0], 0)
        and np.allclose(np.diff(np.vstack([rect, rect[0]]), axis=0).prod(1), 0)
        and len(np.unique(rect, axis=0)) == 4,
        "rectangular stock entry only",
    )
    bore = loop(hole, 3)
    for c in bore:
        c.c = local(c.c)
    side = loop(request["profile"], 3)
    radius = bevel = 0.0
    for edit in treatments:
        require(
            edit["kind"] == "cap_treatment" and edit["cap"] == "end", "extra operation"
        )
        op = edit["operation"]
        if op["kind"] == "fillet" and not radius and not bevel:
            require(
                edit["wall_feature"] == "outer/" + base["outer"]["id"],
                "not stock round",
            )
            a, b = op["radius_mm"]
            radius = a / b
            require(radius > 0, "radius")
        elif op["kind"] == "chamfer" and not bevel:
            require(
                edit["wall_feature"] == "feature/" + request["profile"]["id"] + "/wall"
                and op["setback_first_mm"] == op["setback_second_mm"],
                "not equal opening bevel",
            )
            a, b = op["setback_first_mm"]
            bevel = a / b
            require(bevel > 0, "chamfer")
        else:
            raise ValueError("unsupported edits")
    depth = scalar(request["depth"])
    q = np.vstack([c.c for c in bore])
    require(
        0 < bevel < q[:, 1].min() and q[:, 1].max() < depth < box[1, 1],
        "cut depth or interference",
    )
    require(
        np.all((q[:, 0] > box[0, 0]) & (q[:, 0] < box[0, 1])), "through stock clearance"
    )
    return Design(side, bore, box, depth, bevel, radius, origin, axes)


def fixture():
    path = (
        Path(__file__).resolve().parents[3]
        / "docs/results/opening-bevel-fit/inputs.zip"
    )
    with ZipFile(path) as z:
        doc = json.loads(z.read("feature.json"))
    return doc["section"], [
        {
            k: e[k]
            for k in ("kind", "request", "operation", "wall_feature", "cap")
            if k in e
        }
        for e in doc["edits"]
    ]
