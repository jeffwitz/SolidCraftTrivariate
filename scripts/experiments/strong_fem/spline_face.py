"""Independent first moments of the STEP load face, from its actual wires."""

import numpy as np
from scipy.integrate import quad_vec


def edge_integrals(edge):
    def integrand(t):
        x, y, _ = edge.Value(t)
        v = edge.Tangent(t)
        # Green's theorem with symmetric area and two different primitives.
        return np.array([x * v.y - y * v.x, x * x * v.y, -y * y * v.x]) / 2

    value, error = quad_vec(
        integrand, *edge.parameter_interval, epsabs=1e-10, epsrel=1e-12
    )
    if not np.all(np.isfinite(value)) or not error < 1e-7:
        raise ValueError("unresolved STEP moment")
    return value


def wire_integrals(wire):
    # Edge parameter intervals need not follow wire orientation.
    todo = list(wire.edges)
    first = todo.pop()
    start, current = np.array(list(first.start)), np.array(list(first.end))
    total = edge_integrals(first)
    while todo:
        matches = [
            (i, sign, b)
            for i, e in enumerate(todo)
            for sign, a, b in [(1, e.start, e.end), (-1, e.end, e.start)]
            if np.linalg.norm(np.array(list(a)) - current) < 1e-7
        ]
        if len(matches) != 1:
            raise ValueError("ambiguous STEP wire")
        i, sign, end = matches[0]
        total += sign * edge_integrals(todo.pop(i))
        current = np.array(list(end))
    if np.linalg.norm(start - current) >= 1e-7 or total[0] == 0:
        raise ValueError("open or empty wire")
    return np.sign(total[0]) * total


def measure(shape, d):
    top = np.array([*d["centroid"], d["load_z"]])
    candidates = [f for f in shape.faces if abs(f.center[2] - top[2]) < 1e-7]
    if len(candidates) != 1:
        raise ValueError("expected one top")
    face = candidates[0]
    loops = sorted((wire_integrals(w) for w in face.wires), key=lambda t: -t[0])
    area, x, y = loops[0] - sum(loops[1:])
    center = np.array([x / area, y / area, face.center[2]])
    raw = np.linalg.norm(np.array(list(face.center)) - top)
    gap = np.linalg.norm(center - top)
    if not (
        abs(face.mass - d["area"]) < 1e-7
        and abs(area - d["area"]) < 1e-7
        and gap < 1e-7
    ):
        raise ValueError(("STEP load mismatch", area, center, top))
    return dict(
        raw_mm=raw,
        initial=raw < 1e-7,
        wire_mm=gap,
        area_mm2=area,
        area_gap_mm2=abs(area - d["area"]),
    )


def classify(shape, d, rim):
    measure(shape, d)
    for face in shape.faces:
        if abs(face.center[0]) < 1e-7:
            face.name = "clamp"
        elif abs(face.center[2] - d["load_z"]) < 1e-7:
            face.name = "end"
        else:
            face.name = "free"
    for edge in set(shape.edges):
        if abs(edge.center[2] - d["H"]) < 1e-7:
            edge.maxh = rim


if __name__ == "__main__":
    from netgen.occ import OCCGeometry
    from spline_body import verify
    from spline_cases import CASES
    from leaf_report import write

    audit = []
    for k in CASES:
        d = verify(k)
        shape = OCCGeometry(k + ".step").shape
        row = measure(shape, d)
        print(k, row, flush=True)
        audit.append(dict(case=k, **row))
    write("faces.csv", audit)
