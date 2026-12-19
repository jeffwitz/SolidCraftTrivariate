"""Read the physical traces of the frozen, audited orthogonal sweep, not its sketches."""

from dataclasses import replace
from pathlib import Path
import json
from hashlib import sha256
import numpy as np
from scipy.interpolate import BSpline
from material_intervals import REF, inputs, require, domain, quad
from check_gallery_geometry import step_content
from depth import stage


def replay():
    raw = Path("feature.json").read_bytes()
    frozen = (REF / "inputs.sha256").read_bytes()
    require(
        sha256(frozen).hexdigest()
        == "d882459b8b0c821ca57e8cc98fb821812670c3864d35704f743296dbca34568d",
        "design manifest changed",
    )
    digest = frozen.decode().split()[0]
    require(sha256(raw).hexdigest() == digest, "not frozen design")
    doc = json.loads(raw)
    audit = json.loads(Path("audit.json").read_text())
    require(
        audit["definition_reproduces_body"]
        and audit["revision"] == "sha256:" + digest
        and audit["body_digest"] == doc["body_digest"],
        "native replay failed",
    )
    require(
        sha256(step_content(Path("native.step").read_bytes())).hexdigest()
        == "18bf6f38b80321a517aff850aa024a61c37dfedac052fceb17cd94dec8c15035",
        "STEP mismatch",
    )
    return doc["body"]


def spans(parent):
    # This sweep has full cubic Bezier pieces, no internal simple knots.
    t = np.array([a / b for a, b in parent["knots"][0]])
    edges, counts = np.unique(t, return_counts=True)
    require(
        parent["degrees"][0] == 3
        and np.all(counts[1:-1] == 3)
        and np.all(counts[[0, -1]] == 4),
        "not a Bezier chain",
    )
    return range(0, 3 * (len(edges) - 1), 3)


def faces(d, body):
    parents = {p["id"]: p for p in body["parents"]}
    for face in body["boundary_regions"]:
        f = face["region"]
        p = parents[f["parent"]]
        a = f["axis"]
        h = (
            np.array(p["controls"], float)
            .reshape(*p["shape"], 4)
            .take(-int(f["upper"]), axis=a)
        )
        w = h[:, :, 3:]
        require(w.min() > 0, "bad weights")
        yield face["lineage"]["role"], p, f, (h[:, :, :3] / w - d.origin) @ d.axes.T, w


def curve(points):
    return BSpline([0] * 4 + [1] * 4, points, 3, extrapolate=False)


def check_cycle(arcs):
    from collections import Counter

    ends = Counter(tuple(p) for c in arcs for p in c.c[[0, -1]])
    require(ends and set(ends.values()) == {2}, "open or branched section")


def verify_walls(d, body, bore, side):
    # Match the entire chains, not their order or the names of the parents.
    recovered = [set(), set()]
    for role, p, f, P, W in faces(d, body):
        if role != "pocket_wall":
            continue
        require(f["axis"] != 0 and np.ptp(W) == 0, "unsupported pocket wall")
        axis = 1 if np.array_equal(P[:, 0, :2], P[:, 1, :2]) else 2
        require(
            np.array_equal(P[:, 0, [0, axis]], P[:, 1, [0, axis]]), "non-extruded wall"
        )
        for i in spans(p):
            recovered[axis - 1].add(tuple(P[i : i + 4, 0, [0, axis]].flatten()))
    for source, seen in zip([bore, side], recovered, strict=True):
        require(
            {tuple(a.c.flatten()) for a in source} == seen, "inconsistent wall profile"
        )


def terminal_span(p, f):
    # Cap treatment is the final full span of the second surface coordinate.
    require(f["axis"] != 2, "treatment direction")
    degree = p["degrees"][2]
    knots = p["knots"][2]
    require(
        f["domain"][1] == [knots[-degree - 2], knots[-1]]
        and knots.count(knots[-degree - 2]) == degree,
        "not a terminal Bezier face",
    )


class Traces:
    def __init__(self, d, body):
        bore = []
        self.lips = []
        rounds = []
        top = []
        floor = []
        for role, p, f, P, W in faces(d, body):
            if role == "cap_chamfer":
                terminal_span(p, f)
                require(
                    f["axis"] != 0
                    and P.shape[1] == 3
                    and np.ptp(W) == 0
                    and np.all(P[:, 1, 1] == d.bevel)
                    and np.all(P[:, 2, 1] == 0)
                    and np.array_equal(P[:, 0, [0, 2]], P[:, 1, [0, 2]])
                    and p["degrees"][2] == 1,
                    "not a ruled entrance",
                )
                for i in spans(p):
                    self.lips.append(P[i : i + 4, 1:, [0, 2]])
            elif role == "pocket_wall" and P[:, :, 2].min() == d.box[2, 0]:
                require(
                    f["axis"] != 0
                    and np.ptp(W) == 0
                    and np.all(P[:, 0, 2] == d.box[2, 0])
                    and np.all(P[:, :, :2] == P[:, :1, :2]),
                    "not a through extrusion",
                )
                for i in spans(p):
                    bore.append(curve(P[i : i + 4, 0, :2]))
            elif role == "cap_fillet":
                terminal_span(p, f)
                require(p["degrees"][2] == 3, "round degree")
                rounds.append(self.round_section(d, P, W))
            elif role == "cap_end":
                top.append(P.reshape(-1, 3))
            elif role == "pocket_floor":
                floor.extend(P[:, :, 1].ravel())
        require(len(floor) > 0 and np.all(np.asarray(floor) == d.depth), "blind floor")
        self.side = [curve(p[:, 0]) for p in self.lips]
        self.bore = bore
        verify_walls(d, body, bore, self.side)
        for loop in [bore, self.side, [curve(p[:, 1]) for p in self.lips]]:
            check_cycle(loop)
        require(
            len(rounds) > 0 and np.allclose(rounds, rounds[0], rtol=0, atol=1e-12),
            "different rounds",
        )
        self.round = curve(rounds[0])
        cap = np.vstack(top)
        require(np.all(cap[:, 2] == d.box[2, 1]), "nonplanar platen")
        require(
            np.allclose(
                np.array([cap[:, :2].min(0), cap[:, :2].max(0)]).T,
                d.box[:2] + [d.radius, -d.radius],
                rtol=0,
                atol=1e-12,
            ),
            "platen extent",
        )
        self.physical = replace(d, bore=bore, side=self.side)

    @staticmethod
    def round_section(d, P, W):
        # Every side uses the same rational meridian (inset, height, weight).
        p = P[:, -4:]
        w = W[:, -4:] / W[:, -4:-3]
        for k in (0, 1):
            if np.ptp(p[:, :, k], axis=0).max() > 1e-12:
                continue
            inset = np.abs(p[:, :, k] - p[:, 0:1, k])
            if not np.allclose(inset[:, -1], d.radius, rtol=0, atol=1e-12):
                continue
            c = np.concatenate((np.stack((inset, p[:, :, 2]), axis=-1) * w, w), axis=-1)
            require(np.allclose(c, c[0], rtol=0, atol=1e-12), "different meridians")
            return c[0]
        raise ValueError("not perimeter round")

    def cap_rule(self, q):
        t, w = quad(np.linspace(0, 1, 5), q)
        h = self.round(t)
        dh = self.round(t, 1)
        inset, z = (h[:, :2] / h[:, 2:]).T
        dz = (dh[:, 1] - z * dh[:, 2]) / h[:, 2]
        require(dz.min() > 0, "round orientation")
        return zip(inset, z, w * dz)

    def entrance(self, y):
        a = y / self.physical.bevel
        return [curve(a * p[:, 0] + (1 - a) * p[:, 1]) for p in self.lips]


def setup():
    d, j = inputs()
    traces = Traces(d, replay())
    old = json.loads((REF.parent / "offset-thb-dirichlet/metrics.json").read_text())
    return d, j, traces, stage(d, old["marks"]["knots"])


def integration(traces, s, q):
    D, L, info = domain(traces.physical, s, q, traces)
    ref = json.loads((REF / "material.json").read_text())["orders"][-1]
    d = traces.physical
    from material_intervals import chart, hit, stations

    pieces, events = chart(d.side, [])
    x, wx = stations(events, q)
    lo, hi = hit(pieces, x)
    side_area = wx @ (hi - lo)
    info["removed"] = float(
        d.bevel * (np.ptp(d.box[0]) * (np.ptp(d.box[2]) - d.radius) - side_area)
        - info["front"]
    )
    print("native", q, len(D), info, flush=True)
    require(
        abs(info["volume"] - ref["after"]) < 0.01
        and abs(info["area"] - 3066.947842) < 0.001
        and abs(info["removed"] - ref["removed"]) < 0.001,
        "native integral mismatch",
    )
    return D, L, info
