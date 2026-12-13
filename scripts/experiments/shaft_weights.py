"""Paired quotient-space controls on the frozen finite-cylinder section."""

import json
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import BSpline
from shaft_compare import G, L, R, grid, exact, integrals, vm

CASES = ["c0-3", "c1-5", "thb-6", "c0-4", "c1-7", "thb-8"]


def read(path):
    return json.loads(path.read_text())


def classical(p):
    x, y, z = p.T
    t = np.column_stack((-y, x, np.zeros(len(z)))) / R
    s = np.zeros((len(z), 3, 3))
    s[:, :, 2] = t
    return t * z[:, None] / G, s + s.transpose(0, 2, 1)


def basis(parent):
    return [
        BSpline([a / b for a, b in axis], np.eye(n), d)
        for axis, n, d in zip(parent["knots"], parent["shape"], parent["degrees"])
    ]


def homogeneous(parent, t):
    b = basis(parent)
    net = np.asarray(parent["controls"], float).reshape(*parent["shape"], 4)

    def value(j):
        return np.einsum(
            "ni,nj,nk,ijkh->nh",
            *(f(x, nu=int(i == j)) for i, (f, x) in enumerate(zip(b, t.T))),
            net,
            optimize=True,
        )

    h = value(-1)
    dh = np.stack([value(j) for j in range(3)], axis=2)
    w = h[:, 3:]
    xyz = h[:, :3] / w
    jac = (dh[:, :3] - xyz[:, :, None] * dh[:, 3:]) / w[:, :, None]
    return xyz, jac, w, dh[:, 3]


def locations(body, p):
    hit = np.zeros(len(p), int)
    for parent in body["parents"]:
        c = np.asarray(parent["controls"], float)
        xyz = c[:, :3] / c[:, 3:]
        ix = np.flatnonzero(((p >= xyz.min(0)) & (p <= xyz.max(0))).all(1))
        if not len(ix):
            continue
        t = np.full_like(p[ix], 0.5)
        for _ in range(20):
            x, j, _, _ = homogeneous(parent, t)
            new = np.clip(t + np.linalg.solve(j, (p[ix] - x)[..., None])[..., 0], 0, 1)
            if np.max(abs(new - t)) < 1e-14:
                break
            t = new
        x, j, w, dw = homogeneous(parent, t)
        ok = np.linalg.norm(x - p[ix], axis=1) < 1e-10
        if not ok.any():
            continue
        hit[ix[ok]] += 1
        yield parent, ix[ok], t[ok], np.linalg.inv(j[ok]), w[ok], dw[ok]
    assert (hit == 1).all(), np.unique(hit, return_counts=True)


def samples(data, locs, weighted):
    n = data["analysis_subdivisions"]
    cells = {}
    for c in data["sampled_cells"]:
        low = np.array(c["domain"])[:, 0]
        key = (c["native_parent_id"], *np.rint(low * n).astype(int))
        assert key not in cells
        cells[key] = c["u_mm"]
    u = np.full((len(grid()), 3), np.nan)
    du = np.full((len(u), 3, 3), np.nan)
    axis = BSpline([0] * 3 + [1] * 3, np.eye(3), 2)
    nodal = np.linalg.inv(axis([0, 0.5, 1.0]))
    for parent, ix, t, inv, w, dw in locs:
        at = np.minimum((t * n).astype(int), n - 1)
        unique, ids = np.unique(at, axis=0, return_inverse=True)
        a = np.array([cells[parent["id"], *q] for q in unique]).reshape(-1, 3, 3, 3, 3)
        if weighted:
            net = np.array(parent["controls"], float)[:, 3].reshape(parent["shape"])
            coeff = [
                f((q[:, None] + [0, 0.5, 1]) / n)
                for f, q in zip(basis(parent), unique.T)
            ]
            weights = np.einsum("nai,nbj,nck,ijk->nabc", *coeff, net, optimize=True)
            a *= weights[..., None]
        local = n * t - at

        def value(j):
            b = [axis(x, nu=int(i == j)) @ nodal for i, x in enumerate(local.T)]
            return np.einsum("ni,nj,nk,nijkh->nh", *b, a[ids], optimize=True)

        v = value(-1)
        dv = n * np.stack([value(i) for i in range(3)], axis=2)
        if weighted:
            v /= w
            dv = (dv - v[:, :, None] * dw[:, None, :]) / w[:, :, None]
        u[ix] = v
        du[ix] = dv @ inv
    assert np.isfinite(du).all() and np.isfinite(u).all()
    s = G * (du + du.transpose(0, 2, 1)) + 2 * G * 0.33 / 0.34 * np.trace(
        du, axis1=1, axis2=2
    )[:, None, None] * np.eye(3)
    return u, s


def relative(a, b):
    return float(np.linalg.norm(a - b) / np.linalg.norm(b))


def measure(u, s, ref, energy, data):
    u0, s0 = ref
    end = grid()[:, 2] >= 10
    return dict(
        cut_u=relative(u, u0),
        cut_sigma=relative(s, s0),
        cut_vm=relative(vm(s), vm(s0)),
        end_sigma=relative(s[end], s0[end]),
        energy_bias=data["strain_energy_n_mm"] / energy - 1,
        residual=data["relative_residual"],
    )


def split(base, combined, ref0, ref):
    a = base - ref0
    b = combined - base - (ref - ref0)
    den = np.sum(ref**2)
    return dict(
        classic_sq=np.sum(a * a) / den,
        mode_sq=np.sum(b * b) / den,
        cross=2 * np.sum(a * b) / den,
        mode_relative=relative(combined - base, ref - ref0),
    )


def compare(original, root, name, locs):
    p = grid()
    simple = classical(p)
    full = exact(p)
    e0 = np.pi * L * R**2 / (4 * G)
    e1 = integrals()["energy"]
    info = {}
    stress = {}
    for prefix in ["", "p-", "r-", "w-"]:
        data = read((original if not prefix else root) / f"{prefix}{name}.json")
        if not prefix:
            info["free"] = data["free_dofs"]
        assert data["free_dofs"] == info["free"] and data["relative_residual"] < 1e-8
        weighted = prefix in ("w-", "r-")
        assert ("rational" in data["field_basis"]) == weighted
        u, s = samples(data, locs, weighted)
        if not prefix:
            old = np.load(original / f"{name}-cut.npz")
            assert relative(s, old["s"]) < 1e-8 and relative(u, old["u"]) < 1e-8
        else:
            np.savez(root / f"{prefix}{name}-cut.npz", u=u, s=s)
        stress[prefix] = s
        is_simple = prefix in ("p-", "r-")
        info[prefix.rstrip("-") or "original"] = measure(
            u, s, simple if is_simple else full, e0 if is_simple else e1, data
        )
    for key, b, c in [("poly_split", "p-", ""), ("rational_split", "r-", "w-")]:
        info[key] = split(stress[b], stress[c], simple[1], full[1])
    info["passed"] = all(
        abs(info["r"][k]) < 1e-7 for k in ("cut_u", "cut_sigma", "energy_bias")
    )
    (root / f"{name}-metrics.json").write_text(json.dumps(info, indent=2) + "\n")
    print(
        name, info["passed"], info["r"]["cut_sigma"], info["w"]["cut_sigma"], flush=True
    )


if __name__ == "__main__":
    original, root = map(Path, sys.argv[1:3])
    body = read(root / "body.json")
    assert body == read(original / "body.json")
    locs = list(locations(body, grid()))
    for name in sys.argv[3:] or CASES:
        compare(original, root, name, locs)
