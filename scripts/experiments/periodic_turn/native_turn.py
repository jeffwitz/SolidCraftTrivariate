"""Local translated collars in the certified straight entry stock. No retile."""

import json
from pathlib import Path
import sys
from types import SimpleNamespace
import numpy as np
from scipy.optimize import brentq
from sympy import QQ
from chart import R, x as u, y as r, z as w
from star_geometry import restrict, controls
from run import require

DIGEST = "ae8c9096b4f23227338fba62a585531ac37d6104c598a86970a08cb47d8be1f9"


def need(ok, why):
    if not ok:
        raise ValueError(why)


def net(parent):
    need(parent["degrees"] == [3, 1, 1], "not a cubic ruled slab")
    raw = np.array(parent["controls"], object).reshape(*parent["shape"], 4)
    W = raw[..., 3]
    need(np.all(W == W.flat[0]) and W.flat[0] > 0, "variable weights")
    return raw[..., :3] / QQ(W.flat[0])


def stock(p):
    X, Y, Z = net(p).transpose(3, 0, 1, 2)
    need(np.all(X == X[:, 0:1, 0:1]) and np.all(np.diff(X[:, 0, 0]) > 0), "sweep graph")
    need(
        np.all(Z[:, :, 0] == Z[:, :, 1]) and np.all(Z[:, 1, 0] > Z[:, 0, 0]), "Z limits"
    )
    need(np.all(Y[:, :, 0] > Y[:, :, 1]), "Y limits")
    return Y[:, :, 1].max(), Y[:, :, 0].min()


def slab_arcs(p, side):
    frame = SimpleNamespace(origin=(0, 0, 0), triad=np.eye(3, dtype=int).tolist())
    cuts = sorted(set(QQ(*v) for v in p["knots"][0]))
    table = {float(t): t for t in cuts}
    for a, b in zip(cuts, cuts[1:]):
        c = {"domain": [(float(a), float(b)), (0, 1), (0, 1)]}
        X, _, Z, W = restrict(p, c, frame, table)
        need(
            W == 1 and not X.diff(r) and not X.diff(w) and not Z.diff(w),
            "not translated",
        )
        yield X, Z.compose(r, side)


def candidates(body):
    pp = {p["id"]: p for p in body["parents"]}
    # The pocket with an entry chamfer, not the other through pocket.
    tags = {
        a["feature"]
        for a in body["boundary_regions"]
        if a["lineage"]["role"] == "cap_chamfer"
    }
    arcs = []
    for a in body["boundary_regions"]:
        if a["feature"] not in tags or a["lineage"]["role"] != "pocket_wall":
            continue
        b = a["region"]
        p = pp[b["parent"]]
        if p["degrees"] != [3, 1, 1]:
            continue
        low, high = stock(p)
        if not low < -20 < high:
            continue
        need(b["axis"] == 1 and b["domain"] == [[[0, 1], [1, 1]]] * 2, "partial face")
        arcs.append((p, int(b["upper"])))
    for sign in (-1, 1):

        def extreme(item):
            return net(item[0])[0 if sign < 0 else -1, 0, 0, 0]

        tip = sign * max(sign * extreme(i) for i in arcs)
        pair = [a for a in arcs if extreme(a) == tip]
        need(len(pair) == 2 and {s for _, s in pair} == {0, 1}, "ambiguous turn")
        neighbors = []
        for p, _ in pair:
            ids = set()
            for link in body["interfaces"]:
                x, y = link["first"], link["second"]
                if y["parent"] == p["id"]:
                    x, y = y, x
                if (
                    x["parent"] == p["id"]
                    and x["axis"] == 0
                    and x["upper"] == (sign > 0)
                ):
                    ids.add(y["parent"])
            neighbors.append(ids)
        shared = set.intersection(*neighbors)
        need(len(shared) == 1, "missing common stock")
        yield sign, tip, pair, pp[shared.pop()], arcs


def chain(p, side, sign, arcs):
    start, end = (0, -1) if sign < 0 else (-1, 0)
    while True:
        q = net(p)
        if not np.all(np.diff(q[:, side, 0, 2]) * (1 - 2 * side) * sign < 0):
            break
        yield p
        adjacent = [
            n
            for n, s in arcs
            if s == side and np.all(net(n)[start, s, 0, [0, 2]] == q[end, s, 0, [0, 2]])
        ]
        if not adjacent:
            break
        need(len(adjacent) == 1, "ambiguous continuation")
        p = adjacent[0]


def layer(sign, tip, pair, neighbor, arcs, extend=False):
    branches = [
        (list(chain(p, s, sign, arcs if extend else [])), s)
        for p, s in sorted(pair, key=lambda item: item[1], reverse=sign > 0)
    ]
    need(all(branch for branch, _ in branches), "turn not strictly monotone")
    bounds = [stock(p) for branch, _ in branches for p in branch] + [stock(neighbor)]
    lo, hi = max(a for a, b in bounds), min(b for a, b in bounds)
    need(lo < -20 < hi, "empty depth")
    other = net(neighbor)
    need(other[-1 if sign < 0 else 0, 0, 0, 0] == tip, "wrong stock")
    width = min(QQ(2), (other[-1, 0, 0, 0] - other[0, 0, 0, 0]) / 2)
    chunks = []
    for branch, s in branches:
        Z = np.concatenate([net(p)[:, s, 0, 2] for p in branch])
        opposite = np.concatenate([net(p)[:, 1 - s, 0, 2] for p in branch])
        need(
            (s == 1 and max(opposite) < min(Z)) or (s == 0 and min(opposite) > max(Z)),
            "opposite limit",
        )
        need(
            other[:, 0, 0, 2].max() <= Z.min() and other[:, 1, 0, 2].min() >= Z.max(),
            "stock height",
        )
        # Assemble in increasing X; reverse the upper wall. This gives
        # increasing Z on the right, decreasing Z on the left.
        seq = [
            arc
            for p in (reversed(branch) if sign > 0 else branch)
            for arc in slab_arcs(p, s)
        ]
        if s == 0:
            seq = [(x.compose(u, 1 - u), z.compose(u, 1 - u)) for x, z in reversed(seq)]
        chunks.append(seq)
    path = sum(chunks, [])
    d = sign * width
    for X, Z in path:
        need(min(controls(d * (hi - lo) * Z.diff(u))) > 0, "nonpositive volume")
    return path, len(chunks[0]), d, lo, hi


def endpoint(p, e):
    return p.compose(u, e).get((0, 0, 0), QQ.zero)


def tangent(arc, e):
    return tuple(endpoint(p.diff(u), e) for p in arc)


def lift(arc, e, d, f, g):
    # At u=e prescribe value f(r) and Cartesian d/dZ at fixed X equal to g(r).
    dx, dz = tangent(arc, e)
    t = u if not e else 1 - u
    Y = w**2 * (1 - w) ** 2
    p = (
        ((1 + 2 * t) * f + (1 - 2 * e) * t * (dz * g + dx * f.diff(r) / d))
        * (1 - t) ** 2
        * Y
    )
    need(p.compose(u, e) == f * Y and p.diff(r).compose(u, e) == f.diff(r) * Y, "trace")
    need(
        (p.diff(u) - dx * p.diff(r) / d).compose(u, e) == dz * g * Y,
        "physical derivative",
    )
    for axis, end in ((u, 1 - e), (r, 1), (w, 0), (w, 1)):
        need(
            not p.compose(axis, end) and not p.diff(axis).compose(axis, end),
            "leaking support",
        )
    return p


def audit(patch):
    path, turn, d, lo, hi = patch
    for left, right in zip(path, path[1:]):
        need(all(endpoint(a, 1) == endpoint(b, 0) for a, b in zip(left, right)), "gap")
        for f, g in [((1 - r) ** 3, R.zero), (R.zero, (1 - r) ** 2)]:
            lift(left, 1, d, f, g)
            lift(right, 0, d, f, g)
    x, z = tangent(path[turn - 1], 1)
    a, b = tangent(path[turn], 0)
    det = x * b - z * a
    dot = x * a + z * b
    return dict(
        min_abs_dz_du=float(
            min(min(controls(Z.diff(u) * (1 if d > 0 else -1))) for _, Z in path)
        ),
        spans=len(path),
        seams=len(path) - 1,
        compact_modes=2 * (len(path) - 1),
        signed_width=float(d),
        depth=[float(lo), float(hi)],
        tangent_cross=str(det),
        aligned=bool(not det and dot > 0),
        kink_radians=float(np.arctan2(abs(float(det)), float(dot))),
    )


def station(patch, xyz, include_outside=False):
    path, _, d, lo, hi = patch
    X, Y, Z = xyz
    if not float(lo) < Y < float(hi):
        return None
    for i, (x, z) in enumerate(path):
        a, b = [float(endpoint(z, e)) for e in (0, 1)]
        if not min(a, b) <= Z <= max(a, b):
            continue
        xx, zz = [
            np.polynomial.Polynomial([float(p.get((j, 0, 0), 0)) for j in range(4)])
            for p in (x, z)
        ]
        t = brentq(lambda v: zz(v) - Z, 0, 1)
        radial = (X - xx(t)) / float(d)
        if include_outside or (0 < radial < 1 and 0 < i + t < len(path)):
            return dict(span=i, parameter=t, radial=radial)
    return None


def construct(source, extend=False):
    body = json.loads(require(source, DIGEST))["body"]
    return [layer(*p, extend=extend) for p in candidates(body)]


def diagnostic(source, extend):
    patches = construct(source, extend)
    report = [audit(p) for p in patches]
    # Only now open the old FEM results, for a support check, not a solve.
    from readback import von_mises

    old = np.load(
        Path(__file__).resolve().parents[3]
        / "docs/results/opening-bevel-fit/stresses.npz"
    )
    vm = von_mises(old["P5"])
    peaks = []
    for i, j in np.ndindex(2, 2):
        xyz = old["xyz"][i, j, vm[i, j].argmax()]
        peaks.append(
            dict(
                line="AB"[i],
                offset=(j + 1) / 2,
                xyz=xyz.tolist(),
                local=[station(p, xyz) for p in patches],
                signed_outside_X_mm=[
                    (q["radial"] - 1) * abs(float(p[2]))
                    if (q := station(p, xyz, True)) and q["radial"] > 0
                    else None
                    for p in patches
                ],
            )
        )
    print(json.dumps(dict(layers=report, peaks=peaks), indent=2))


if __name__ == "__main__":
    diagnostic(Path(sys.argv[1]), "--extend" in sys.argv[2:])
