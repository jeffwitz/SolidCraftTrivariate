"""Frozen rail replay. Only standard Python and the compiled Rust example."""

import hashlib
import json
from fractions import Fraction as Q
from itertools import groupby
from math import comb, sqrt
from pathlib import Path
import subprocess
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[3]
OUTPUT = ROOT / "docs/results/recipe-rails"


def known():
    z = ROOT / "docs/results/opening-bevel-fit/inputs.zip"
    assert (
        hashlib.sha256(z.read_bytes()).hexdigest()
        == "e55c9026f881becd3771a49cc1960129182cbe252902bb19794a61227895dc68"
    )
    with ZipFile(z) as f:
        feature = json.loads(f.read("feature.json"))
    a = feature["section"]["base"]["operations"][0]
    b = feature["edits"][0]["request"]["profile"]
    for key, op in [("through", a), ("transverse", b)]:
        yield (
            key,
            {k: op[k] for k in ("id", "nurbs_entities", "operation_id") if k in op},
        )


def reserved():
    for i in range(1, 17):
        net = [(1, 0, 1), (1, 1, 1), (0, 2, 2)]
        curves = []
        for k in range(4):
            c = [
                [v * (2 + i) ** j for v in (x * (i + 2), y * (i + 3), w)]
                for j, (x, y, w) in enumerate(net)
            ]
            curves.append(
                dict(id=str(k), degree=2, controls=c, knots=[0] * 3 + [1] * 3)
            )
            net = [(-y, x, w) for x, y, w in net]
        label = f"reserved-{i:02}"
        yield label, dict(id=label, nurbs_entities=curves)


def evaluate(net, t):
    """Direct binomial evaluation; never call the constructor or de Casteljau."""
    n = len(net) - 1
    basis = [comb(n, k) * t**k * (1 - t) ** (n - k) for k in range(n + 1)]
    return [sum(a * b for a, b in zip(row, basis)) for row in zip(*net)]


def point_speed2(net, t):
    x, y, w = evaluate(net, t)
    n = len(net) - 1
    d = [[n * (v - u) for u, v in zip(a, b)] for a, b in zip(net, net[1:])]
    a, b, c = evaluate(d, t)
    return (x / w, y / w), ((w * a - x * c) ** 2 + (w * b - y * c) ** 2) / w**4


def verify(entity, rows):
    p = entity["degree"]
    assert 0 < len(rows) <= 32 and entity["knots"] == [0] * (p + 1) + [1] * (p + 1)
    orig = entity["controls"]
    assert len(orig) == p + 1 and all(h[2] > 0 for h in orig)
    speeds = [point_speed2(orig, Q(t))[1] for t in (0, 1)]
    end = time = Q(0)
    lo, hi = map(Q, rows[0]["speed2"])
    assert 0 < hi <= 16 * lo
    for i, r in enumerate(rows):
        assert r["start"] == ("ClockSplit" if i else "Entity")
        assert tuple(map(Q, r["speed2"])) == (lo, hi)
        net = [list(map(Q, h)) for h in r["controls"]]
        assert len(net) == len(orig) and all(h[2] > 0 for h in net)
        a, b = map(Q, r["source"])
        u, v = map(Q, r["time"])
        lam = Q(r["lambda"])
        lower, h = map(Q, r["local_speed2"])
        assert (
            0 < h <= 16 * lower and lo <= lower / (v - u) ** 2 <= h / (v - u) ** 2 <= hi
        )
        assert a == end < b and u == time < v and lam > 0
        for k in range(2 * p + 1):
            s = Q(k, 2 * p)
            den = 1 + (lam - 1) * s
            loc = a + (b - a) * lam * s / den
            y, d = point_speed2(orig, loc)
            x, w = point_speed2(net, s)
            assert x == y and lower <= w <= h
            assert w == d * ((b - a) * lam / den**2) ** 2
        end, time = b, v
    assert end == time == 1
    return dict(
        id=entity["id"],
        charts=len(rows),
        before_lower=sqrt(max(speeds) / min(speeds)),
        after_upper=sqrt(hi / lo),
    )


def replay(label, contour):
    exe = ROOT / "target/release/examples/recipe_rails"

    def run():
        return subprocess.check_output([exe], input=json.dumps(contour).encode())

    data = run()
    assert run() == data
    groups = []
    for name, recs in groupby(
        map(json.loads, data.splitlines()), key=lambda row: row["entity"]
    ):
        rows = list(recs)
        assert all(
            r["operation"] == contour.get("operation_id", contour["id"]) for r in rows
        )
        groups.append((name, rows))
    entities = contour["nurbs_entities"]
    assert [name for name, _ in groups] == [e["id"] for e in entities]
    scores = [verify(e, g[1]) for e, g in zip(entities, groups)]
    for e, f in zip(entities, entities[1:] + entities[:1]):
        assert (
            point_speed2(e["controls"], Q(1))[0] == point_speed2(f["controls"], Q(0))[0]
        )
    (OUTPUT / f"{label}.jsonl").write_bytes(data)
    return scores


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    OUTPUT.mkdir(exist_ok=True)
    scores = {}
    for cohort in (known(), reserved()):
        for key, c in cohort:
            scores[key] = replay(key, c)
            print(key, scores[key])
    (OUTPUT / "checks.json").write_text(json.dumps(scores, indent=2) + "\n")
