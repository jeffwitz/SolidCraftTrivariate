"""Independent physical-point inversion and stress readback for fitted C5-P."""

import json
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np
from scipy.spatial import cKDTree
from space import ROOT, load
from maps import geometry, constitutive
from jumps import recover

REF = ROOT / "docs/results/opening-bevel-fit"


def controls():
    p = REF / "stresses.npz"
    assert (
        sha256(p.read_bytes()).hexdigest()
        == "eacd156572c59e0be551caa54cb59668228a3c297a8b53a96ffdb6745264bcc5"
    )
    return np.load(p)


def locate(mesh, xyz):
    pts = xyz.reshape(-1, 3)
    t = cKDTree(pts)
    point = np.empty_like(pts)
    owner = np.full(len(pts), -1, int)
    count = np.zeros(len(pts), int)
    dist = np.full(len(pts), np.inf)
    for e, net in enumerate(mesh.nets):
        hull = (net[..., :3] / net[..., 3:]).reshape(-1, 3)
        low = hull.min(0)
        high = hull.max(0)
        ids = np.asarray(
            t.query_ball_point(
                (low + high) * 0.5, np.linalg.norm(high - low) * 0.5 + 1e-8
            ),
            int,
        )
        if not len(ids):
            continue
        ids = ids[np.all((pts[ids] >= low - 1e-8) & (pts[ids] <= high + 1e-8), axis=1)]
        if not len(ids):
            continue
        x = np.full((len(ids), 3), 0.5)
        for _ in range(18):
            v, j = geometry(net, x)
            delta = (np.linalg.inv(j) @ (v - pts[ids])[..., None])[..., 0]
            y = (x - delta).clip(0, 1)
            diff = abs(y - x).max()
            x = y
            if diff < 1e-13:
                break
        err = np.linalg.norm(geometry(net, x)[0] - pts[ids], axis=1)
        hit = err < 1e-9
        count[ids[hit]] += 1
        ok = hit & (owner[ids] < 0)
        point[ids[ok]] = x[ok]
        owner[ids[ok]] = e
        dist[ids[ok]] = err[ok]
    if np.min(count) == 0:
        raise ValueError(("missing physical samples", np.where(count == 0)))
    return (
        owner,
        point,
        dict(
            missing=int(sum(count == 0)),
            ties=int(sum(count > 1)),
            worst_mm=dist.max(),
            macros=len(set(owner)),
        ),
    )


def sample(field, owners, x, xyz):
    stress = np.empty((len(x), 3, 3))
    for e in np.unique(owners):
        k = np.flatnonzero(owners == e)
        y, _, _, g = field.evaluate(e, x[k])
        assert np.max(abs(y - xyz.reshape(-1, 3)[k])) < 1e-9
        stress[k] = constitutive(g)
    assert np.isfinite(stress).all()
    return stress.reshape(*xyz.shape, 3)


def vm(s):
    mean = np.trace(s, axis1=-2, axis2=-1) / 3.0
    return np.sqrt(1.5) * np.linalg.norm(
        s - mean[..., None, None] * np.eye(3), axis=(-1, -2)
    )


def errors(x, y):
    return np.linalg.norm(x - y, axis=-1) / np.linalg.norm(y, axis=-1)


def describe(s, xyz, fem):
    x = vm(s)
    y = vm(fem)
    ix = x.argmax(2)
    iy = y.argmax(2)
    jj = tuple(np.indices(ix.shape))
    distance = np.linalg.norm(xyz[(*jj, ix)] - xyz[(*jj, iy)], axis=-1)
    return dict(
        vm=errors(x, y).tolist(),
        tensor=errors(s.reshape(2, 2, -1), fem.reshape(2, 2, -1)).tolist(),
        peak_mpa=x.max(2).tolist(),
        station=ix.tolist(),
        distance_mm=distance.tolist(),
    )


def run(root, names):
    ref = controls()
    xyz = ref["xyz"]
    mesh = load()
    owners, x, check = locate(mesh, xyz)
    print("inversion", check, flush=True)
    (root / "probes.json").write_text(json.dumps(check, indent=2) + "\n")
    for tag in names:
        field = recover(mesh, root / (tag + ".npz"))
        s = sample(field, owners, x, xyz)
        stats = describe(s, xyz, ref["P5"])
        print(tag, stats, flush=True)
        np.save(root / (tag + "-stress.npy"), s)
        (root / (tag + "-profiles.json")).write_text(
            json.dumps(stats, indent=2, allow_nan=False) + "\n"
        )


if __name__ == "__main__":
    run(Path(sys.argv[1]), sys.argv[2:])
