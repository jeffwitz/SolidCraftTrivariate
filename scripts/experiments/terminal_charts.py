"""Experimental native terminal charts for a regular pyramid in a local frame."""

from math import sin, cos, pi, hypot
from pathlib import Path
import json, sys


def build(n, r, h, ops):
    if (
        n < 4
        or r <= 0
        or h <= 0
        or not ops
        or any(
            i not in range(n) or kind not in ("fillet", "chamfer") or d <= 0
            for i, (kind, d) in ops.items()
        )
    ):
        raise ValueError("invalid fan or selection")
    theta = pi / n
    c = cos(theta)
    s = sin(theta)
    scale = h / hypot(r, h)
    norm = hypot(scale * s, c)
    ca, sa = scale * s / norm, c / norm
    # Project contact lines along the slant edge into a horizontal section.
    offsets = []
    for i in range(n):
        k, d = ops.get(i, ("sharp", 0))
        if k == "fillet":
            d *= ca / sa
        offsets.append(d / norm)
    meetings = [(offsets[i] + offsets[(i + 1) % n]) / (2 * s) for i in range(n)]
    tip = max(meetings)
    if not 0 < tip < r:
        raise ValueError("no terminal interval")
    top = h * (1 - tip / r)

    def xy(i, rho, side):
        # Both patches must consume the very same terminal vertex.
        if rho == tip and side == -1 and meetings[i - 1] == tip:
            return xy((i - 1) % n, rho, 1)
        phi = 2 * i * theta
        return complex(cos(phi), sin(phi)) * (rho + offsets[i] * complex(-s, side * c))

    patches = []
    for i in range(n):
        if i in ops:
            k, d = ops[i]
            rows = []
            for rho in [r, tip]:
                row = [(xy(i, rho, -1), 1), (xy(i, rho, 1), 1)]
                if k == "fillet":
                    row.insert(
                        1, (rho * complex(cos(2 * i * theta), sin(2 * i * theta)), sa)
                    )
                rows.append(row)
            patches.append((f"{k}-{i}", 2 * i * theta - theta / 2, rows))
        rows = [[(xy(i, rho, 1), 1), (xy((i + 1) % n, rho, -1), 1)] for rho in [r, tip]]
        a = 2 * i * theta + (theta / 2 if i in ops else 0)
        if (n + len(ops)) % 2 and i == meetings.index(min(meetings)):
            b = 2 * (i + 1) * theta - (theta / 2 if (i + 1) % n in ops else 0)
            mid = [((p[0] + q[0]) / 2, 1) for p, q in rows]
            patches.append((f"wall-{i}", a, [[row[0], m] for row, m in zip(rows, mid)]))
            a = (a + b) / 2
            rows = [[m, row[1]] for m, row in zip(mid, rows)]
        patches.append((f"wall-{i}", a, rows))
    m = len(patches)
    # Quadrilateral core fan, with two outer strips per core cell.
    inner = [tip * c * complex(cos(a), sin(a)) / 4 for _, a, _ in patches]
    body = dict(
        schema="native_nurbs_body_v1",
        embedded_edges=[],
        parents=[],
        interfaces=[],
        boundary_regions=[],
    )

    def face(id, axis, side):
        return dict(
            parent=id, axis=axis, upper=bool(side), domain=[[[0, 1], [1, 1]]] * 2
        )

    def join(p, q, flip=False):
        body["interfaces"].append(
            dict(
                first=p,
                second=q,
                orientation=dict(swap=False, flip_first=flip, flip_second=False),
            )
        )

    def outer(f, name):
        body["boundary_regions"].append(
            dict(
                region=f,
                feature=name,
                lineage=dict(
                    role="lateral"
                    if f["axis"] != 2
                    else "cap_end"
                    if f["upper"]
                    else "cap_start",
                    operation_id="terminal",
                ),
                metadata={},
            )
        )

    def parent(id, rows):
        shape = [2, len(rows[0][0]), 2]
        controls = []
        for u in range(2):
            for v in range(shape[1]):
                for k in range(2):
                    p, w = rows[u][k][v]
                    weight = round(w * 10**10)
                    controls.append(
                        [
                            (
                                4 * round(x * weight / 4)
                                if weight == 10**10
                                else round(x * weight)
                            )
                            for x in (p.real, p.imag, k * top)
                        ]
                        + [weight]
                    )
        if shape[1] == 3:
            for k in range(2):
                controls[2 + k] = [
                    (a + b) // 2 for a, b in zip(controls[k], controls[k + 4])
                ]
        body["parents"].append(
            dict(
                id=id,
                shape=shape,
                degrees=[d - 1 for d in shape],
                knots=[[[0, 1]] * d + [[1, 1]] * d for d in shape],
                controls=controls,
            )
        )
        for k in range(2):
            outer(face(id, 2, k), ["base", "terminal"][k])

    def core(i):
        return "core-" + str(i % (m // 2))

    def ring(i):
        return "ring-" + str(i % m)

    for i, (tag, _, row) in enumerate(patches):
        a, b = inner[i], inner[(i + 1) % m]
        line = [(a, 1), (b, 1)]
        if len(row[0]) == 3:
            line.insert(1, ((a + b) / 2, 1))
        parent(ring(i), [[line] * 2, row])
        outer(face(ring(i), 0, 1), tag)
        join(face(ring(i), 1, 1), face(ring(i + 1), 1, 0))
        j = i // 2
        join(face(core(j), i % 2, 1), face(ring(i), 0, 0), bool(i % 2))
        if i % 2 == 0:
            parent(
                core(j),
                [[[(0j, 1), (inner[(i + 2) % m], 1)]] * 2, [[(a, 1), (b, 1)]] * 2],
            )
            join(face(core(j), 0, 0), face(core(j + 1), 1, 0))
    return body


if __name__ == "__main__":
    out = Path(sys.argv[1])
    out.mkdir(exist_ok=True, parents=True)
    for k in ["fillet", "chamfer", "mixed"]:
        for count in (1, 2, 8):
            if count == 1 and k == "mixed":
                continue
            ops = {
                i: (
                    (("fillet", 0.25) if i % 2 else ("chamfer", 0.1))
                    if k == "mixed"
                    else (k, 0.25)
                )
                for i in range(count)
            }
            (out / f"{k}-{count}.json").write_text(json.dumps(build(8, 10, 20, ops)))

    if "--seeded" in sys.argv:
        import random

        rng = random.Random(137)
        for i in range(50):
            n = rng.choice([6, 8, 10, 12])
            r = rng.randint(8, 16)
            h = rng.randint(14, 32)
            ids = rng.sample(range(n), rng.randint(1, n))
            ops = {
                j: (rng.choice(["fillet", "chamfer"]), rng.choice([0.125, 0.25, 0.375]))
                for j in ids
            }
            (out / f"generated-{i}.json").write_text(json.dumps(build(n, r, h, ops)))
