"""Independent numerical readback and energy identities at fresh sites."""

from collections import defaultdict
import json
from pathlib import Path
import sys
import numpy as np
from domain import Mesh, reference
from physical import evaluate, defect, make, group, params
from clocks import check
from strips import verify
from maps import constitutive, LAM, MU, Field
from space import load, Space
from imposed import adapted
from travel import select


def maximum(report, key, t):
    z = float(np.max(abs(t)))
    if not np.isfinite(z):
        raise ValueError("nonfinite residual")
    report[key] = max(z, report.get(key, 0.0))


def energy(report, g, n):
    a = (g @ n[:, :, None])[:, :, 0]
    h = a[:, :, None] * n[:, None, :]
    maximum(report, "normal_only", g - h)
    eps = (g + g.transpose(0, 2, 1)) / 2
    sigma = constitutive(g) / MU
    traction = (sigma @ n[:, :, None])[:, :, 0]
    normal = np.sum(traction * n, axis=1)
    shear = traction - normal[:, None] * n
    w = 0.5 * np.sum(sigma * eps, axis=(1, 2))
    # Frobenius products, no engineering shear weights.
    maximum(
        report,
        "strain_norm",
        (eps**2).sum((1, 2)) - 0.5 * ((a * a).sum(1) + (a * n).sum(1) ** 2),
    )
    maximum(report, "energy_normal", w - 0.5 * (traction * a).sum(1))
    maximum(
        report,
        "energy_traction",
        w - 0.5 * (normal**2 / (2 + LAM / MU) + (shear * shear).sum(1)),
    )
    return w


def original(m, d):
    # Rebuild the existing matched upper-platen L0, not this audit's
    # formulas. Scatter a random nodal vector to global Bernstein controls.
    mesh = load()
    s = Space(adapted(mesh, tuple(select(mesh, False))), np.zeros(len(mesh.nets), int))
    if s.n != m.n or s.nfree != 3 * (m.n - len(m.essential["base"])):
        raise ValueError("L0 size")
    z = np.full_like(d, np.nan)
    for c, (ids, t), key in zip(m.cells, s.maps, mesh.keys, strict=True):
        if c.key != key or not np.array_equal(t, np.eye(27)):
            raise ValueError("L0 ordering")
        h = reference(False)[3] @ d[c.ids]
        if np.any(abs(z[ids] - h) > 1e-12):
            raise ValueError("Bernstein trace")
        z[ids] = h
    if not np.isfinite(z).all():
        raise ValueError("scattered coefficients")
    return Field(s, z)


def audit(m, old=False):
    nodes = make(m, 0)
    rng = np.random.default_rng(28417)
    uv = rng.uniform(0.025, 0.975, (12, 2))
    tri = uv.copy()
    tri[tri.sum(1) > 1] = 1 - tri[tri.sum(1) > 1]
    data = rng.uniform(-0.05, 0.05, (m.n, 3))
    ref = original(m, data) if old else None
    errors = {}
    raw = {}
    peaks = defaultdict(list)
    centers = []
    stats = []
    for pair in m.internal:
        check(pair)
        sites = tri if len(pair[0][2]) == 3 else uv
        cols, jump, frame, x, tang = defect(pair, sites)
        maximum(errors, "value_jump", jump[:, :, 0])
        maximum(errors, "tangential", tang)
        normal = np.cross(frame[:, :, 0], frame[:, :, 1])
        normal /= np.linalg.norm(normal, axis=1)[:, None]
        z = jump[:, :, 1:] @ normal[:, :, None]
        maximum(errors, "scalar_normal", jump[:, :, 1:] - z * normal[:, None, :])
        w = energy(errors, data[cols].T @ jump[:, :, 1:], normal)
        s = float(abs(z).max())
        peaks[group(pair)].append(s)
        centers.append(x.mean(0))
        stats.append([s, float(w.max())])
    r = rng.uniform(0.1, 0.9, (4, 3))
    for c in m.cells:
        xi = r.copy()
        if c.prism:
            xi[:, 0] *= 1 - xi[:, 1]
        y, j, u, g, b, d = evaluate(c, xi)
        maximum(errors, "partition", u.sum(1) - 1)
        maximum(errors, "zero_sum", g.sum(1))
        maximum(errors, "affine_value", u @ nodes[c.cols] - y)
        maximum(errors, "affine_gradient", nodes[c.cols].T @ g - np.eye(3))
        maximum(raw, "affine_value", d[0])
        maximum(raw, "affine_gradient", d[1:].transpose(1, 2, 0) @ np.linalg.inv(j))
        if old:
            y0, j0, u0, g0 = ref.evaluate(c.index, xi)
            maximum(errors, "original_map", y0 - y)
            maximum(errors, "original_jacobian", j0 - j)
            maximum(errors, "original_value", u0 - u @ data[c.cols])
            maximum(errors, "original_gradient", g0 - data[c.cols].T @ g)
    for c, s, poly in m.external:
        tag = c.tags[s]
        if tag in ("base", "top"):
            mask = np.isin(c.cols, list(m.essential[tag]))
            x, _, u, *_ = evaluate(c, params(poly, uv)[0])
            maximum(errors, tag + "_constant", u[:, mask].sum(1) - 1)
            maximum(errors, tag + "_leakage", u[:, ~mask])
            h = nodes[list(m.essential[tag])[0], 2]
            maximum(errors, tag + "_flat", x[:, 2] - h)
    out = dict(
        residuals=errors,
        uncorrected=raw,
        peak_normal_per_face={
            k: dict(faces=len(v), minimum=min(v), maximum=max(v))
            for k, v in peaks.items()
        },
        success=max(errors.values()) <= 1e-8,
        sites=uv.tolist(),
    )
    return out, dict(centers=np.array(centers), diagnostics=np.array(stats))


def main(which, folder):
    m = Mesh.load(which)
    print(m.base, flush=True)
    report, faces = audit(m, which == "H")
    report["axial"] = verify(m)
    name = Path(folder) / f"{which}-readback"
    name.with_suffix(".json").write_text(json.dumps(report, indent=2) + "\n")
    np.savez_compressed(str(name) + ".npz", **faces)
    print(report)
    if not report["success"]:
        raise ValueError("readback gate")


if __name__ == "__main__":
    main(*sys.argv[1:])
