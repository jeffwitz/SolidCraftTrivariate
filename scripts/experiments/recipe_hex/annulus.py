"""Independent J1 readback of emitted volumes (Python, NumPy)."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import comb, pi, sqrt
import subprocess
from zipfile import ZipFile

import numpy as np

from rails import ROOT, point_speed2

OUT = ROOT / "docs/results/recipe-annulus"
EXE = ROOT / "target/release/examples/recipe_annulus"


def plate(a, b, x, y):
    def chain(name, nets):
        rows = []
        for k, net in enumerate(nets):
            n = len(net)
            rows.append(
                dict(
                    id=f"{name}-{k}",
                    degree=n - 1,
                    knots=[0] * n + [1] * n,
                    controls=net,
                )
            )
        return dict(id=name, nurbs_entities=rows)

    net = [(1, 0, 1), (1, 1, 1), (0, 2, 2)]
    arcs = []
    for i in range(4):
        arcs.append([[a * u + x * w, b * v + y * w, w] for u, v, w in net])
        net = [(-v, u, w) for u, v, w in net]
    p = [[-12, -12, 1], [12, -12, 1], [12, 12, 1], [-12, 12, 1]]
    outline = chain("rim", [[u, v] for u, v in zip(p, p[1:] + p[:1])])
    cut = dict(
        chain("bore", arcs),
        operation="remove",
        operation_id="through",
        z_interval_mm=[0, 8],
    )
    return dict(
        base_operation_id="plate",
        family="sketch_layers_v2",
        height_mm=8,
        operations=[cut],
        outer=outline,
    )


def known():
    yield "circle", plate(4, 4, 0, 0), (4, 4, 0, 0)
    p = ROOT / "docs/results/opening-bevel-fit/inputs.zip"
    assert (
        sha256(p.read_bytes()).hexdigest()
        == "e55c9026f881becd3771a49cc1960129182cbe252902bb19794a61227895dc68"
    )
    with ZipFile(p) as z:
        base = json.loads(z.read("feature.json"))["section"]["base"]
    # Exact integer spellings for the diagnostic, never round input dimensions.
    (op,) = base["operations"]
    h = base["height_mm"]
    assert int(h) == h and op["z_interval_mm"] == [0, h]
    base["height_mm"] = int(h)
    op["z_interval_mm"] = [0, int(h)]
    yield "through", base, None


def reserved():
    for i in range(1, 13):
        ellipse = (4 + i % 3, 3 + i % 2, i % 5 - 2, i % 3 - 1)
        yield f"held-{i:02}", plate(*ellipse), ellipse


def area(loop):
    # Green integral via exact binomial products of original, equal-weight curves.
    result = Q(0)
    for e in loop["nurbs_entities"]:
        p = e["degree"]
        assert len(set(h[2] for h in e["controls"])) == 1
        net = [(Q(x, w), Q(y, w)) for x, y, w in e["controls"]]
        for i, (x, y) in enumerate(net):
            for j, ((u, v), (s, t)) in enumerate(zip(net, net[1:])):
                result += (x * (t - v) - y * (s - u)) * Q(
                    comb(p, i) * comb(p - 1, j), 4 * comb(2 * p - 1, i + j)
                )
    return abs(result)


def jacobian(net, points):
    def values(p):
        return np.array(
            [comb(p, i) * (1 - points) ** (p - i) * points**i for i in range(p + 1)]
        ).T

    def ev(a):
        return np.einsum(
            "pi,qj,rk,ijkd->pqrd",
            *(values(n - 1) for n in a.shape[:3]),
            a,
            optimize=True,
        )

    h = ev(net)
    w = h[..., 3:]
    out = []
    for i, n in enumerate(net.shape[:3]):
        d = ev((n - 1) * np.diff(net, axis=i))
        out.append((d[..., :3] - d[..., 3:] * h[..., :3] / w) / w)
    return np.stack(out, axis=-1)


def numeric(net, rec):
    h = np.vectorize(float, otypes=[float])(net)
    x, w = np.polynomial.legendre.leggauss(12)
    vol = np.einsum("ijk,i,j,k", np.linalg.det(jacobian(h, (1 + x) / 2)), w, w, w) / 8
    j = jacobian(h, np.linspace(0, 1, 5))
    det = np.linalg.det(j)
    kappa = np.linalg.cond(j)
    scaled = det / np.prod(np.linalg.norm(j, axis=-2), axis=-1)
    assert det.min() >= float(Q(rec["det_lower"])) * (1 - 1.0e-11) > 0
    assert kappa.max() <= sqrt(Q(rec["kappa_squared_upper"])) * (1 + 1.0e-11)
    return vol, float(kappa.max()), float(scaled.min())


def source_wall(rec, net, src, ellipse):
    r, i, j = rec["cell"]
    (op,) = src["operations"]
    assert (
        rec["stock"] == src["base_operation_id"]
        and rec["removal"] == op["operation_id"]
    )
    name = "outer" if r else "inner"
    loop = src["outer"] if r else op
    (e,) = [e for e in loop["nurbs_entities"] if e["id"] == rec[name]]
    p = e["degree"]
    assert e["knots"] == [0] * (p + 1) + [1] * (p + 1)
    original = e["controls"]
    u, v = map(Q, rec[name + "_interval"])
    a, b = map(Q, rec["inner_chart"])
    lam = Q(rec["lambda"])
    assert 0 <= min(u, v) < max(u, v) <= 1 and 0 <= a < b <= 1 and lam > 0

    def parameter(t):
        s = u + t * (v - u)
        return s if r else a + (b - a) * lam * s / (1 - s + lam * s)

    def euclidean(row):
        return [[x, y, w] for x, y, z, w in row]

    wall = euclidean(net[-1 if r else 0, :, 0, :])
    # Cross products are polynomial of degree ≤ degree(wall)+p. Check the
    # stronger conic equation on 2*degree(wall)+1 distinct exact parameters.
    n = 2 * max(p, len(wall) - 1)
    for k in range(n + 1):
        t = Q(k, n)
        (x, y), _ = point_speed2(wall, t)
        assert (x, y) == point_speed2(original, parameter(t))[0]
        if not r and ellipse:
            rx, ry, cx, cy = ellipse
            assert ((x - cx) / rx) ** 2 + ((y - cy) / ry) ** 2 == 1
    return (name, e["id"]), sorted([parameter(Q(0)), parameter(Q(1))])


def verify(name, src, ellipse, data):
    records = list(map(json.loads, data.splitlines()))
    m = len(records) // 8
    assert 3 <= m <= 32 and len(records) == 8 * m
    dims = (2, m, 4)
    cells = {tuple(rec["cell"]): rec for rec in records}
    assert set(cells) == set(product(*map(range, dims)))
    edges = Counter()
    faces = {}
    intervals = defaultdict(list)
    metrics = []
    bounds = []
    leaves = 0
    for key, rec in cells.items():
        degree = np.array(rec["degree"])
        assert min(degree) >= 2 and 0 < Q(rec["kappa_squared_upper"]) <= 2500
        bounds.append(sqrt(Q(rec["kappa_squared_upper"])))
        leaves += rec["leaves"]
        assert 1 <= rec["leaves"] <= 256
        net = np.array(
            [[Q(v) for v in h] for h in rec["controls"]], dtype=object
        ).reshape(*(degree + 1), 4)
        assert (net[..., 3] > 0).all()
        for k in range(3):
            row = net[:, :, k, :]
            assert (
                row[..., 2] == row[..., 3] * Q((2 * key[2] + k) * src["height_mm"], 8)
            ).all()
            assert (row[..., [0, 1, 3]] == net[:, :, 0, :][..., [0, 1, 3]]).all()
        if not key[2]:
            label, span = source_wall(rec, net, src, ellipse)
            intervals[label].append(span)
        for axis in range(3):
            for end in (0, 1):
                face = np.take(net, -end, axis=axis)
                faces[key, axis, end] = (face.shape, tuple(face.flat))
            for a, b in product([0, 1], repeat=2):
                lo = [a, b]
                lo.insert(axis, 0)
                edges[
                    axis,
                    tuple(
                        (x + k) % d if j == 1 else x + k
                        for j, (x, k, d) in enumerate(zip(key, lo, dims))
                    ),
                ] += 1
        metrics.append(numeric(net, rec))
    assert len(intervals) == len(src["outer"]["nurbs_entities"]) + len(
        src["operations"][0]["nurbs_entities"]
    )
    for spans in intervals.values():
        t = 0
        for a, b in sorted(spans):
            assert t == a < b
            t = b
        assert t == 1
    inner = 0
    for key in cells:
        for axis, n in enumerate(dims):
            if axis != 1 and key[axis] + 1 == n:
                continue
            other = list(key)
            other[axis] = (other[axis] + 1) % n
            assert faces[key, axis, 1] == faces[tuple(other), axis, 0]
            inner += 1
    extraordinary = []
    for (axis, key), count in edges.items():
        if all(j in (axis, 1) or 0 < key[j] < dims[j] for j in range(3)) and count != 4:
            extraordinary.append((axis, key, count))
    volume = sum(v for v, k, d in metrics)
    hole = pi * ellipse[0] * ellipse[1] if ellipse else area(src["operations"][0])
    ref = (area(src["outer"]) - hole) * src["height_mm"]
    rel = abs(volume - float(ref)) / float(ref)
    assert rel <= 1.0e-9
    return dict(
        case=name,
        sectors=m,
        elements=len(cells),
        interior_faces=inner,
        exterior_faces=6 * len(cells) - 2 * inner,
        extraordinary=extraordinary,
        proof_leaves=leaves,
        max_bound=max(bounds),
        max_sample=max(k for v, k, d in metrics),
        min_scaled=min(d for v, k, d in metrics),
        volume=float(volume),
        reference=str(ref),
        relative=float(rel),
        sha256=sha256(data).hexdigest(),
    )


def solve(name, src, ellipse):
    def run():
        return subprocess.check_output([EXE], input=json.dumps(src).encode())

    data = run()
    assert data == run()
    score = verify(name, src, ellipse, data)
    if name in ("circle", "through"):
        (OUT / f"{name}.jsonl").write_bytes(data)
    return score


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    OUT.mkdir(exist_ok=True)
    scores = []
    for cohort in (known(), reserved()):
        for case in cohort:
            try:
                scores.append(solve(*case))
            except (AssertionError, subprocess.CalledProcessError) as err:
                scores.append(dict(case=case[0], failed=str(err) or "oracle veto"))
            print(scores[-1], flush=True)
    (OUT / "checks.json").write_text(json.dumps(scores, indent=2) + "\n")
    if any("failed" in s for s in scores):
        raise SystemExit(1)
