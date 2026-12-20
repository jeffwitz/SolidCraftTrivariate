"""Raw physical samples including strict prism ownership. No stress smoothing."""

import json
from pathlib import Path
import sys
import numpy as np
from scipy.spatial import cKDTree
from axial import Body, Trial
from maps import geometry, constitutive
from travel import RESULTS
from readout import controls


def locate(m, pts):
    tree = cKDTree(pts)
    owners = np.full(len(pts), -1, int)
    params = np.zeros_like(pts)
    error = 0.0
    closest = 1.0
    for c in m.cells:
        h = c.net.reshape(-1, 4).astype(float)
        x = h[:, :3] / h[:, 3:]
        low = x.min(0)
        high = x.max(0)
        idx = np.array(
            tree.query_ball_point(
                (low + high) * 0.5, np.linalg.norm(high - low) * 0.5 + 1e-8
            ),
            int,
        )
        idx = idx[((pts[idx] >= low - 1e-8) & (pts[idx] <= high + 1e-8)).all(1)]
        if not len(idx):
            continue
        r = np.full((len(idx), 3), 0.5)
        if c.prism:
            r[:, :2] = 1 / 3
        net = c.net.astype(float)
        for _ in range(24):
            v, j = geometry(net, r)
            s = np.linalg.solve(j, (v - pts[idx])[..., None])[..., 0]
            new = np.clip(r - s, 0, 1)
            if c.prism:
                new[:, :2] /= np.maximum(1, new[:, :2].sum(1))[:, None]
            delta = abs(new - r).max()
            r = new
            if delta < 1e-13:
                break
        dist = np.linalg.norm(geometry(net, r)[0] - pts[idx], axis=1)
        ok = dist < 1e-9
        if not ok.any():
            continue
        chosen = idx[ok]
        a = r[ok]
        edge = np.minimum(a, 1 - a).min()
        if c.prism:
            edge = min(edge, (1 - a[:, :2].sum(1)).min())
        if edge <= 1e-10 or (owners[chosen] >= 0).any():
            raise ValueError(("tied station", c.key, chosen, edge))
        owners[chosen] = c.index
        params[chosen] = a
        error = max(error, float(dist[ok].max()))
        closest = min(closest, float(edge))
    if np.min(owners) < 0:
        raise ValueError(("missing site", np.where(owners < 0)))
    return (
        owners,
        params,
        dict(
            max_inverse_mm=error,
            min_reference_distance=closest,
            cells=len(set(owners)),
            wedge_hits=sum(int(m.cells[i].prism) for i in owners),
        ),
    )


def read(root, key, *, additional=(), source=None, quadratics="0b1"):
    body = Body(key)
    m = body.m
    sites = np.load(root / "sites.npz")
    x = sites["xyz"]
    old = controls()["xyz"]
    rim = np.load(RESULTS / "mixed-bezier/sites.npz")["xyz"]
    pts = np.vstack([x, old.reshape(-1, 3), rim.reshape(-1, 3)])
    a = len(x)
    b = a + old.size // 3
    owners, uvw, report = locate(m, pts)
    inside = np.array([m.cells[i].plug for i in owners[:a]])
    if not np.array_equal(
        inside,
        np.array([k.split("-")[-1] in ("plug", "layers") for k in sites["group"]]),
    ):
        raise ValueError(("unexpected plug ownership", np.where(inside)))
    print(key, report, flush=True)
    for factory, kind, folder in [
        (Trial, k, source or root) for k in quadratics
    ] + list(additional):
        s = factory(body, kind)
        tags = [s.key + load + str(q) for q in (6, 4) for load in "PU"]
        sol = np.hstack([np.load(folder / (t + ".npz"))["u"] for t in tags])
        data = np.zeros((len(pts), sol.shape[1]))
        grad = np.zeros((*data.shape, 3))
        for i in np.unique(owners):
            hit = np.flatnonzero(owners == i)
            c = m.cells[i]
            v, _, u, g = s.evaluate(c, uvw[hit])
            d = sol[s.cols(c)]
            if abs(v - pts[hit]).max() > 1e-9:
                raise ValueError("wrong material point")
            data[hit] = u @ d
            grad[hit] = d.T @ g
        for k, t in enumerate(tags):
            y = slice(k * 3, k * 3 + 3)
            sigma = constitutive(grad[:, y])
            u = data[:, y]
            if not np.isfinite(sigma).all():
                raise ValueError("bad readback")
            np.savez_compressed(
                root / (t + "-stress.npz"),
                xyz=x,
                near=sigma[:a],
                u=u[:a],
                opening=sigma[a:b].reshape(*old.shape, 3),
                rim=sigma[b:].reshape(*rim.shape, 3),
            )
            if t in ("H0P6", "H0U6"):
                before = np.load(folder / ("bern-" + t[2] + ".npy"))
                nodal = np.stack([sol[c.ids, y] for c in m.cells])
                report[t] = float(abs(nodal - before).max())
    print(report)
    (root / (key + "-locate.json")).write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    read(Path(sys.argv[1]), sys.argv[2])
