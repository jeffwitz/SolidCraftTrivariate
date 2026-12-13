"""Exact finite shaft and independent sampling of the numerical fields."""

import json
from pathlib import Path
import sys
import numpy as np
from scipy.special import j1, jv, jn_zeros
from scipy.integrate import quad
from scipy.spatial import cKDTree
from native_analysis.sample_nodal_fields import evaluate
from shaft_fem import sample

R, L = 5.0, 12.0
G = 70000 / 2.66
k = jn_zeros(2, 1)[0] / R
angle = 0.17


def exact(points):
    x, y, z = points.T
    r = np.hypot(x, y)
    er = np.column_stack([x / r, y / r, np.zeros_like(x)])
    et = np.column_stack([-y / r, x / r, np.zeros_like(x)])
    a = j1(k * r)
    sh = np.sinh(k * z) / np.cosh(k * L)
    v = (z * r / R + 2 * a * sh / k) / G
    tz = r / R + 2 * a * np.cosh(k * z) / np.cosh(k * L)
    tr = -2 * jv(2, k * r) * sh
    b = tr[:, None] * er
    b[:, 2] = tz
    s = et[:, :, None] * b[:, None, :]
    return v[:, None] * et, s + s.transpose(0, 2, 1)


def integrals():
    torque = np.pi * R**3 / 2
    energy = np.pi / G * (L * R**2 / 4 + 2 * R**2 * j1(k * R) ** 2 * np.tanh(k * L) / k)

    def work(r):
        u, s = exact(np.array([[r, 0, L]]))
        return np.pi * r * u[0, 1] * s[0, 1, 2]

    def force(r):
        return 2 * np.pi * r * r * (r / R + 2 * j1(k * r))

    np.testing.assert_allclose(
        [quad(force, 0, R)[0], quad(work, 0, R)[0]],
        [torque, energy],
        rtol=1e-10,
        atol=0,
    )
    return dict(energy=energy, torque=torque, k=k)


def grid():
    d, z = np.meshgrid(
        ((np.arange(192) + 0.5) / 192 - 0.5) * 9.5, (np.arange(240) + 0.5) / 240 * L
    )
    return np.column_stack(
        [d.ravel() * np.cos(angle), d.ravel() * np.sin(angle), z.ravel()]
    )


def iga(root, cells, p):
    parents = {
        c["id"]: c for c in json.loads((root / "body.json").read_text())["parents"]
    }
    material = dict(young_mpa=70000, poisson=0.33)
    tree = cKDTree(p)
    u = np.full_like(p, np.nan)
    s = np.full((len(p), 3, 3), np.nan)
    for cell in cells:
        parent = parents[cell["native_parent_id"]]

        def field(t):
            return evaluate(
                parent, cell, t, material, stresses=True, trace=True, point_cloud=True
            )

        a = evaluate(parent, cell, np.linspace(0, 1, 3), material, stresses=False)[
            0
        ].reshape(-1, 3)
        lo, hi = a.min(0), a.max(0)
        ix = np.array(
            tree.query_ball_point((hi + lo) / 2, 0.55 * np.linalg.norm(hi - lo)), int
        )
        if not len(ix):
            continue
        ix = ix[((p[ix] >= lo - 0.02) & (p[ix] <= hi + 0.02)).all(1)]
        if not len(ix):
            continue
        t = np.full((len(ix), 3), 0.5)
        for _ in range(10):
            xyz, _, _, jac = field(t)
            step = np.linalg.solve(jac, (p[ix] - xyz)[..., None])[..., 0]
            updated = np.clip(t + step, 0, 1)
            if np.max(abs(t - updated)) < 1e-13:
                break
            t = updated
        xyz, v, stress, _ = field(t)
        ok = np.linalg.norm(xyz - p[ix], axis=1) < 1e-10
        u[ix[ok]] = v[ok]
        s[ix[ok]] = stress[ok]
    return u, s


def vm(s):
    dev = s - np.trace(s, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
    return np.sqrt(1.5 * np.sum(dev**2, axis=(1, 2)))


def run(root, name):
    p = grid()
    ref = integrals()
    u0, s0 = exact(p)
    data = json.loads((root / f"{name}.json").read_text())
    u, s = (
        sample(root / f"{name}.npz", p)
        if name.startswith("fem")
        else iga(root, data.pop("sampled_cells"), p)
    )
    assert np.isfinite(u).all() and np.isfinite(s).all()
    np.savez(root / f"{name}-cut.npz", u=u, s=s)
    values = {
        j: data[j]
        for j in (
            "free_dofs",
            "cells",
            "strain_energy_n_mm",
            "relative_residual",
            "integrated_volume_mm3",
            "torque",
            "thb_marked",
            "thb_radius_nm",
            "c1_interparent_faces",
        )
        if j in data
    }
    values["energy_bias"] = data["strain_energy_n_mm"] / ref["energy"] - 1
    for label, mask in [("cut", p[:, 2] > 0), ("end", p[:, 2] >= 10)]:
        for key, v, r in [("u", u, u0), ("sigma", s, s0), ("vm", vm(s), vm(s0))]:
            values[label + "_" + key] = np.linalg.norm((v - r)[mask]) / np.linalg.norm(
                r[mask]
            )
    print(name, values, flush=True)
    (root / f"{name}-metrics.json").write_text(json.dumps(values, indent=2) + "\n")


def check_field():
    """Additional finite-difference diagnostics, separate from the protocol gates."""
    p = grid()[::157].copy()
    d = np.eye(3) * 1e-4
    g = np.stack([(exact(p + v)[0] - exact(p - v)[0]) / 2e-4 for v in d], axis=-1)
    s = G * (g + g.transpose(0, 2, 1)) + 2 * G * 0.33 / 0.34 * np.trace(
        g, axis1=1, axis2=2
    )[:, None, None] * np.eye(3)
    div = sum(
        (exact(p + v)[1] - exact(p - v)[1])[:, :, j] / 2e-4 for j, v in enumerate(d)
    )
    print("Hooke", abs(s - exact(p)[1]).max(), "div", abs(div).max())
    assert abs(s - exact(p)[1]).max() < 1e-7 and abs(div).max() < 1e-7
    p[:, 2] = 0
    assert not np.any(exact(p)[0])
    p[:, :2] *= R / np.linalg.norm(p[:, :2], axis=1)[:, None]
    p[:, 2] = np.linspace(0, L, len(p))
    normal = p.copy() / R
    normal[:, 2] = 0
    assert np.max(abs((exact(p)[1] @ normal[..., None]))) < 1e-12


if __name__ == "__main__":
    check_field()
    print(integrals())
    for name in sys.argv[2:]:
        run(Path(sys.argv[1]), name)
