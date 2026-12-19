"""Independent numerical readback. Never promotes a map to a certificate."""

import numpy as np
from scipy.interpolate import BPoly, BSpline


def evaluate(net, axes, widths):
    h = np.asarray(net, float)
    center = h[0, 0, 0, :3] / h[0, 0, 0, 3]
    h = h.copy()
    h[..., :3] -= h[..., 3:] * center

    def value(j):
        rows = [a[int(i == j)] for i, a in enumerate(axes)]
        return np.einsum("ia,jb,kc,abcd->ijkd", *rows, h, optimize=True).reshape(-1, 4)

    v = value(None)
    if np.min(v[:, 3]) <= 0:
        raise ValueError("invalid rational denominator")
    f = v[:, :3] / v[:, 3:]
    d = np.stack([value(i) * s for i, s in enumerate(widths)], axis=2)
    return f + center, (d[:, :3] - d[:, 3:] * f[:, :, None]) / v[:, 3:, None]


def parent_values(p, domain, nodes):
    axes = []
    widths = []
    for (lo, hi), k, d, n, x in zip(
        domain, p["knots"], p["degrees"], p["shape"], nodes
    ):
        knots = np.array([a / b for a, b in k])
        if not hi > lo or np.any((knots > lo) & (knots < hi)):
            raise ValueError("not a single native span")
        spline = BSpline(knots, np.eye(n), d, extrapolate=False)
        t = lo + (hi - lo) * x
        # One-sided native derivatives at knots of arbitrary multiplicity.
        t[x == 0] = np.nextafter(lo, hi)
        t[x == 1] = np.nextafter(hi, lo)
        axes.append([spline(t, nu) for nu in (0, 1)])
        widths.append(hi - lo)
    return evaluate(np.array(p["controls"]).reshape(*p["shape"], 4), axes, widths)


def check(p, domain, source, net, results):
    nodes = np.linspace(0, 1, 5)
    axes, widths = [], []
    for n, (a, b), (left, r) in zip(net.shape, source, domain):
        poly = BPoly(np.eye(n)[:, None, :], [0, 1])
        x = float((left - a) / (b - a)) + nodes * float((r - left) / (b - a))
        axes.append([poly(x, nu) for nu in (0, 1)])
        widths.append(float((r - left) / (b - a)))
    xyz, j = evaluate(net, axes, widths)
    numeric = np.array(domain, float)
    _, ref = parent_values(p, numeric, [nodes] * 3)

    def norm(v):
        return np.linalg.norm(v, axis=(1, 2)).max()

    err = norm(ref - j) / norm(ref)
    if not err <= 1e-8:
        raise ValueError(("parent readback", p["id"], err))
    for cap, record in results.items():
        if "n" in record and not np.linalg.cond(ref / record["n"]).max() <= cap * (
            1 + 1e-7
        ):
            raise ValueError(("condition violation", p["id"], cap))
    cond = np.linalg.cond(ref)
    i = int(cond.argmax())
    return dict(
        relative_j_error=float(err),
        center_mm=xyz[len(j) // 2].tolist(),
        sample_max_kappa=float(cond[i]) if np.isfinite(cond[i]) else None,
        sample_xyz_mm=xyz[i].tolist(),
        max_column_mm=np.linalg.norm(j, axis=1).max(axis=0).tolist(),
    )


def historical(parents, cells, witnesses, metrics):
    out = []
    g = (np.polynomial.legendre.leggauss(4)[0] + 1) / 2
    for name in ("fitted", "matched-rail-smooth8"):
        site = metrics[name]["traces"]["worst"]
        for w, face in zip(witnesses[name], site["faces"], strict=True):
            c = cells[w["cell"]]
            if c["native_parent_id"] != w["parent"] or face[:2] != [
                w["cell"],
                w["axis"],
            ]:
                raise ValueError("witness identity mismatch")
            nodes = [g, g]
            nodes.insert(w["axis"], np.array([face[2]]))
            x, j = parent_values(
                parents[w["parent"]], np.array(c["domain"], float), nodes
            )
            distances = np.linalg.norm(x - site["xyz"], axis=1)
            i = np.argmin(distances)
            if not distances[i] <= 1e-7:
                raise ValueError("historical station mismatch")
            out.append(float(abs(np.linalg.cond(j[i]) / w["condition"] - 1)))
    if not max(out) <= 1e-5:
        raise ValueError(("historical mismatch", out))
    return out
