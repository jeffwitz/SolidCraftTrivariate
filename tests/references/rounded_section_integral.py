"""Direct tensor quadrature, independent of the Rust field and mesher.

Multi-span parameter lines use SciPy B-splines. The loads are 1 MPa on the rounding only.
Positive sampled determinants are a diagnostic, never a proof of regularity.
"""
import json
import re
import sys
from math import comb
from pathlib import Path

import numpy as np


def basis(d, u, derivative=False):
    if derivative:
        b = basis(d - 1, u)
        return d * (np.pad(b, ((0, 0), (1, 0))) - np.pad(b, ((0, 0), (0, 1))))
    return np.stack([comb(d, i) * u**i * (1 - u)**(d - i)
                     for i in range(d + 1)], axis=1)


def partials(parent, nodes):
    shape = parent["shape"]
    ds = parent["degrees"]
    net = np.asarray(parent["controls"], dtype=float).reshape(*shape, 4)
    net /= net[..., 3].max()

    def evaluate(derivative=None):
        mats = [basis(d, u, k == derivative) for k, (d, u) in enumerate(zip(ds, nodes))]
        for i, d in enumerate(ds):
            if shape[i] != d + 1:
                from scipy.interpolate import BSpline
                t = [a / b for a, b in parent["knots"][i]]
                mats[i] = BSpline(t, np.eye(shape[i]), d)(nodes[i], nu=int(derivative == i))
        return np.einsum("ui,vj,wk,ijkh->uvwh", *mats, net, optimize=True)

    h = evaluate()
    xyz = h[..., :3] / h[..., 3:]
    return [(g[..., :3] - g[..., 3:] * xyz) / h[..., 3:]
            for g in map(evaluate, range(3))]


def integral(body, order):
    x, w = np.polynomial.legendre.leggauss(order)
    x, w = (x + 1) / 2, w / 2
    parents = {p["id"]: p for p in body["parents"]}
    def quadrature(parent, axis):
        t = sorted(set(a / b for a, b in parent["knots"][axis]))
        spans = list(zip(t, t[1:]))
        return (np.concatenate([a + (b - a) * x for a, b in spans]),
                np.concatenate([(b - a) * w for a, b in spans]))

    volume = 0.
    for parent in parents.values():
        nodes, weights = zip(*(quadrature(parent, i) for i in range(3)))
        jac = np.stack(partials(parent, nodes), axis=-1)
        det = np.linalg.det(jac)
        assert det.min() > 0
        volume += np.einsum("i,j,k,ijk->", *weights, det)
    force = np.zeros(3)
    for f in body["boundary_regions"]:
        if f["lineage"].get("role") != "rolling_surface":
            continue
        r = f["region"]
        assert r["domain"] == [[[0, 1], [1, 1]]] * 2
        k = r["axis"]
        assert k == 2
        (t, wt), (v, wv) = [quadrature(parents[r["parent"]], i) for i in (0, 1)]
        u = [t, v, x]
        u[k] = np.array([float(r["upper"])])
        d = partials(parents[r["parent"]], u)
        normal = np.cross(d[(k + 1) % 3], d[(k + 2) % 3]).squeeze(k)
        force += (-1 if r["upper"] else 1) * np.einsum("i,j,ijk->k", wt, wv, normal)
    assert np.linalg.norm(force) > 0
    return volume, force


if __name__ == "__main__":
    body = json.loads(Path(sys.argv[1]).read_text())
    v, f = integral(body, 18)
    v0, f0 = integral(body, 12)
    print("volume_mm3", v, "force_N", f.tolist())
    np.testing.assert_allclose(v, v0, rtol=1e-10)
    # A symmetry component can vanish. Use a single ULP of the vector
    # norm as the rounding floor for cancellation in that component.
    np.testing.assert_allclose(f, f0, rtol=1e-10, atol=np.spacing(np.linalg.norm(f)))
    if len(sys.argv) > 2:
        log = Path(sys.argv[2]).read_text()
        for key, expected in (("force_N", f), ("reaction_N", -f)):
            value = json.loads(re.search(key + r" (\[[^\]]+\])", log)[1])
            np.testing.assert_allclose(value, expected, rtol=1e-7, atol=1e-8)
        computed = float(re.search(r"volume_mm3 (\S+)", log)[1])
        np.testing.assert_allclose(computed, v, rtol=1e-8)
