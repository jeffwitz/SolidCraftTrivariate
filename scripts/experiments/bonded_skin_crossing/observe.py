"""One-sided physical traces without stress recovery; only for postprocessing."""

from pathlib import Path
import json
import numpy as np
from material_intervals import axes, quad
from read_field import band_values, inverse, stress
from skin import design, CORE, SKIN, NU, in_skin, require
from sleeves import Sleeve


def gradient(p, s, net):
    g = []
    for i in range(3):
        x, y, z = [a(t, int(i == k)) for k, (a, t) in enumerate(zip(s, p.T))]
        v = x @ net.reshape(net.shape[0], -1)
        v = np.einsum("pi,pij->pj", y, v.reshape(len(p), net.shape[1], -1))
        g.append(np.einsum("pi,pij->pj", z, v.reshape(len(p), -1, 3)))
    return np.stack(g, axis=-1)


def projections(b, p):
    ids = np.flatnonzero(
        (p[:, 1] > b.y0)
        & (p[:, 1] < b.y1)
        & (p[:, 0] >= b.net[:, 0].min())
        & (p[:, 0] <= b.net[:, 0].max())
    )
    uv, ok = inverse(b, p[ids][:, [0, 2]])
    ids = ids[ok]
    t = np.c_[uv[ok], p[ids, 1]]
    require(
        np.max(np.abs(b.plane(*t[:, :2].T, geom=True)[0] - p[ids][:, [0, 2]])) < 1e-9,
        "inverse",
    )
    return ids, t


def tractions(b, s, net, coeff, detailed=False):
    a, w = quad(b.u.t, 4)
    y, v = quad(b.y0 + (b.y1 - b.y0) * b.y.t, 4)
    t = np.stack(np.meshgrid(a, y, indexing="ij"), axis=-1).reshape(-1, 2)
    x, y = t.T
    uv = np.full_like(x, 0.5)
    p, J = b.plane(x, uv, geom=True)
    n = np.c_[J[:, 0, 1], np.zeros_like(x), -J[:, 0, 0]]
    speed = np.linalg.norm(n, axis=1)
    n /= speed[:, None]
    weight = np.outer(w, v).ravel() * speed
    g = gradient(np.c_[p[:, 0], y, p[:, 1]], s, net)
    traces = []
    u = []
    for r, E in [(0.0, SKIN), (1.0, CORE)]:
        _, du, h = band_values(
            b, coeff, np.c_[x, np.nextafter(0.5, r) * np.ones_like(x), y]
        )
        u.append(du)
        sigma = stress(g + h, dict(young_mpa=E, poisson=NU))
        traces.append(np.einsum("pij,pj->pi", sigma, n))
    jump = traces[0] - traces[1]
    mean = (traces[0] + traces[1]) / 2

    def rms(a):
        return float(np.sqrt(np.average((a * a).sum(1), weights=weight)))

    peak = np.linalg.norm(jump, axis=1)
    gap = np.linalg.norm(u[0] - u[1], axis=1).max()
    ratio = rms(jump) / rms(mean)
    if detailed:
        return x, y, weight, peak, np.linalg.norm(mean, axis=1), a, v
    return dict(
        count=len(peak),
        area=weight.sum(),
        max_gap=gap,
        peak=peak.max(),
        jump_rms=rms(jump),
        mean_rms=rms(mean),
        relative=ratio,
        passed=bool(ratio <= 0.05 and gap <= 1e-7),
    )


def main():
    d, _, _ = design()
    s = list(axes(d))
    dims = [len(a.c) for a in s]
    n = int(np.prod(dims))
    xyz = np.load("probes.npz")["xyz"]
    p = xyz.reshape(-1, 3) - d.origin
    phase = in_skin(xyz.reshape(-1, 3))
    require(
        np.array_equal(phase.reshape(2, 2, -1).sum(-1), [[2224, 0], [2224, 0]]),
        "line material",
    )
    bands = [Sleeve(d, i) for i in (False, True)]
    maps = [projections(b, p) for b in bands]
    for ids, t in maps:
        print("in sleeve", len(t), flush=True)
        require(np.array_equal(t[:, 1] < 0.5, phase[ids]), "phase mismatch")
    out = {}
    data = {}
    for tag in ["bulk6", "band6", "bulk9", "band9"]:
        v = np.load(tag + ".npy").reshape(-1, 3)
        net = v[:n].reshape(*dims, 3)
        v = v[n:]
        g = gradient(p, s, net)
        tr = []
        for b, (ids, t) in zip(bands, maps):
            c = (v[: b.n] if len(v) else np.zeros((b.n, 3))).reshape(-1, b.shape[-1], 3)
            v = v[b.n :]
            g[ids] += band_values(b, c, t)[2]
            tr.append(tractions(b, s, net, c))
        require(not len(v) and np.isfinite(g).all(), "field")
        out[tag] = tr
        data[tag] = (
            stress(g, dict(young_mpa=1.0, poisson=NU))
            * np.where(phase, SKIN, CORE)[:, None, None]
        ).reshape(*xyz.shape, 3)
        print(tag, tr, flush=True)
    Path("traces.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    np.savez_compressed("samples.npz", **data)


if __name__ == "__main__":
    main()
