"""J2a corpus and independent readback. Run from root with PYTHONPATH=."""

from collections import defaultdict
from hashlib import sha256
from math import comb, pi
from random import Random
import json
from zipfile import ZipFile

import numpy as np
from gmpy2 import mpq as Q
from annulus import ROOT, jacobian
from pocket import face_key
from rails import known
from bevel import collar

APPROX = Q(1, 1000)


def named():
    (_, sketch) = list(known())[1]
    with ZipFile(ROOT / "docs/results/opening-bevel-fit/inputs.zip") as f:
        req = json.loads(f.read("feature.json"))["edits"][-1]
    op = req["operation"]
    assert req["wall_feature"] == "feature/" + sketch["id"] + "/wall"
    assert op["kind"] == "chamfer" and op["setback_first_mm"] == op["setback_second_mm"]
    nets = {}
    for e in sketch["nurbs_entities"]:
        assert (
            e["degree"] == 3
            and e["knots"] == [0] * 4 + [1] * 4
            and len({w for x, y, w in e["controls"]}) == 1
        )
        nets[e["id"]] = np.array([[Q(x, w), Q(y, w)] for x, y, w in e["controls"]])
    return nets, Q(*op["setback_first_mm"])


def oval(a, b):
    f = Q(11, 20)
    x = np.array([[Q(1), Q(0)], [Q(1), -f], [f, Q(-1)], [Q(0), Q(-1)]])
    out = {}
    for i in range(4):
        out[str(i)] = x * [a, b]
        x = np.stack((x[:, 1], -x[:, 0]), axis=1)
    return out


def evaluate(c, t):
    # de Casteljau on independent source and delivered edge nets
    while len(c) > 1:
        c = (1 - t) * c[:-1] + t * c[1:]
    return c[0]


def weights(n, x):
    return np.stack(
        [comb(n, i) * x**i * (1 - x) ** (n - i) for i in range(n + 1)], axis=1
    )


def oracle(src, d, strips):
    x, w = np.polynomial.legendre.leggauss(20)
    x = (x + 1) / 2
    w /= 2
    points = np.linspace(0, 1, 13)
    visited = defaultdict(list)
    incidence = defaultdict(list)
    perimeter = removed = err = number = 0
    for c in src.values():
        v = weights(2, x) @ (3 * np.diff(c.astype(float), axis=0))
        perimeter += w @ np.linalg.norm(v, axis=1)
    for i, s in enumerate(strips):
        a, b = s.interval
        visited[s.source].append((a, b))
        assert 0 <= a < b <= 1 and 0 < s.bound <= 2500
        u, v = s.nets(d)
        for row, net in enumerate([u, v]):
            assert net.shape == (6, 3, 3, 4) and (net[..., 3] == 1).all()
            for k in range(3):
                for hi in [0, 1]:
                    key, sg = face_key(net.take(-hi, axis=k))
                    incidence[key].append(
                        (i, row, k, hi, sg * (-1) ** k * (2 * hi - 1))
                    )
            j = jacobian(net.astype(float), np.linspace(0, 1, 4))
            assert np.linalg.det(j).min() > 0
            observed = np.linalg.cond(j).max()
            assert observed**2 <= float(s.bound) * (1 + 1e-10)
            number = max(number, observed)
        assert np.array_equal(u[:, :, -1], v[:, :, 0])
        assert (
            np.all(u[:, 0, 0, 2] == 0)
            and np.all(u[:, 0, -1, 2] == d)
            and np.all(v[:, 0, -1, 2] == 3 * d)
        )
        c = src[s.source]
        for k in range(6):
            t = Q(k, 5)
            expected = evaluate(c, a + (b - a) * t)
            for net in [u[:, 0, -1], v[:, 0, 0], v[:, 0, -1]]:
                assert np.array_equal(evaluate(net, t)[:2], expected)
        assert np.array_equal(u[:, 0, 1], (u[:, 0, 0] + u[:, 0, -1]) / 2)
        ideal_t = weights(2, float(a) + points * float(b - a)) @ np.diff(
            c.astype(float), axis=0
        )
        ideal_n = ideal_t[:, ::-1] * [-1, 1] / np.linalg.norm(ideal_t, axis=1)[:, None]
        delta = (u[:, 0, 0, :2] - u[:, 0, -1, :2]).astype(float)
        err = max(
            err,
            np.linalg.norm(
                weights(5, points) @ delta - float(d) * ideal_n, axis=1
            ).max(),
        )
        # Integrate the wedge excluded by the bevel with depths y and
        # displacements s*delta for 0<=s<=1-y/D. Integrate s,y first.
        t = weights(4, x) @ (5 * np.diff(u[:, 0, -1, :2].astype(float), axis=0))
        dw = weights(4, x) @ (5 * np.diff(delta, axis=0))
        normal = weights(5, x) @ delta
        removed += (
            float(d) * w @ np.linalg.det(np.stack([t / 2 + dw / 6, normal], axis=1))
        )
    n = len(strips)
    for key in src:
        iv = visited[key]
        assert (
            iv[0][0] == 0
            and iv[-1][1] == 1
            and all(a[1] == b[0] for a, b in zip(iv, iv[1:]))
        )
    pairs = 0
    for hits in incidence.values():
        i, row, k, hi, sg = hits[0]
        if k == 1 or (k == 2 and hi == row):
            assert len(hits) == 1
        else:
            pairs += 1
            assert len(hits) == 2 and hits[1][4] == -sg and hits[1][2:4] == (k, 1 - hi)
            assert hits[1][:2] == (
                ((i + (1 if hi else -1)) % n, row) if k == 0 else (i, 1 - row)
            )
    assert pairs == 3 * n and err <= float(min(APPROX, d / 512))
    ideal = perimeter * float(d) ** 2 / 2 + pi * float(d) ** 3 / 3
    assert abs(removed / ideal - 1) < 0.002
    return dict(
        hexes=2 * n,
        interfaces=pairs,
        max_bound=float(max(s.bound for s in strips)) ** 0.5,
        sampled_condition=float(number),
        error_mm_sample=float(err),
        removed_mm3=float(removed),
        parallel_mm3=float(ideal),
    )


def check(sketch, d, full=True):
    a = collar(sketch, d, APPROX)
    shifted = {key: c[:, ::-1] * [-2, 2] + [11, -17] for key, c in sketch.items()}
    b = collar(shifted, 2 * d, APPROX)
    assert len(a) == len(b)
    for x, y in zip(a, b):
        assert (x.source, x.interval, x.bound) == (y.source, y.interval, y.bound)
        assert np.array_equal(x.wall[:, ::-1] * [-2, 2] + [11, -17], y.wall)
        assert np.array_equal(x.offset[:, ::-1] * [-2, 2], y.offset)
    if not full:
        return

    def digest(rows):
        return sha256(
            " ".join(
                str(v) for row in rows for net in row.nets(d) for v in net.flat
            ).encode()
        ).hexdigest()

    tag = digest(a)
    assert tag == digest(collar(sketch, d, APPROX))
    return dict(sha256=tag, **oracle(sketch, d, a))


def reject():
    for name in ["broken", "zero", "corner", "budget", "reverse"]:
        sketch = oval(5, 4)
        o = sketch["0"]
        if name == "broken":
            o[0, 0] += Q(1, 10**18)
        if name == "zero":
            o[1] = o[0]
        if name == "corner":
            o[1] = o[0] + [1, 0]
        if name == "reverse":
            sketch = {k: v[::-1] for k, v in reversed(list(sketch.items()))}
        before = repr(sketch)
        try:
            collar(sketch, Q(1, 4), APPROX, budget=2 if name == "budget" else 1024)
        except ValueError:
            assert before == repr(sketch)
        else:
            raise AssertionError(name)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    reject()
    rng = Random(67219)
    for _ in range(50):
        check(
            oval(Q(rng.randint(30, 80), 10), Q(rng.randint(30, 80), 10)),
            Q(rng.randint(15, 30), 100),
            False,
        )
    print("50 generated and moved, 5 refusals", flush=True)
    report = {"spline": check(*named())}
    print(report, flush=True)
    for i in range(1, 9):
        report[f"held-{i}"] = check(oval(5 + i, 4 + i % 3), Q(1, 4))
    (ROOT / "docs/results/recipe-bevel.json").write_text(
        json.dumps(report, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
