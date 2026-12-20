"""Frozen physical stations, all-hex readback and one-sided mixed stresses."""

import json
from itertools import product
import sys
from pathlib import Path
import numpy as np
from maps import Field, constitutive
from readout import locate, sample, controls
from travel import setup, RESULTS
from travel_score import imposed_field
from rim_space import sectors, Mixed
from rim_elements import evaluate, pieces, tet_vertices


def stations(secs):
    polar = np.array(
        list(product([12, 28, 44, 60, 76], [0.45, 0.8], [0.23, 0.53, 0.81]))
    )
    theta, rho, t = polar.T
    x = rho * np.cos(np.deg2rad(theta))
    z = rho * np.sin(np.deg2rad(theta))
    # Design positions, not shape evaluations. Independent circular sections.
    a, b, c = np.array([s.xyz for s in secs]).transpose(2, 0, 1, 3)
    stations = (
        a[:, None]
        + (b - a)[:, None] * x[:, None, None]
        + (c - a)[:, None] * z[:, None, None]
    )
    xyz = stations[:, :, 0] * (1 - t[:, None]) + stations[:, :, 1] * t[:, None]
    return xyz, polar


def baseline(root):
    space, patch = setup(False)
    secs = list(sectors(space))
    xyz, polar = stations(secs)
    old = controls()["xyz"]
    owners, x, near = locate(space.mesh, xyz)
    other, y, far = locate(space.mesh, old)
    removed = set(e for sec in secs for e in sec.old)
    if (
        near["ties"]
        or far["ties"]
        or not set(owners) <= removed
        or set(other) & removed
    ):
        raise ValueError("ambiguous site or wrong population")
    if np.min(np.minimum(x, 1 - x)) < 1e-10:
        raise ValueError("probe on macro boundary")
    fields = {}
    for load in "PU":
        field = imposed_field(RESULTS / "recipe-dirichlet", load + "4", space, patch)
        fields[load] = sample(field, owners, x, xyz)
        fields[load + "far"] = sample(field, other, y, old)
    info = dict(near=near, far=far)
    print(info)
    (root / "sites.json").write_text(json.dumps(info, indent=2) + "\n")
    np.savez_compressed(
        root / "sites.npz",
        xyz=xyz,
        polar=polar,
        tapered=[sec.tapered for sec in secs],
        **fields,
    )


def rim_field(secs, mode, xyz, sol):
    tensors = []
    for sec, row in zip(secs, xyz, strict=True):
        a, b, c = sec.xyz.transpose(1, 0, 2)
        axis = a[1] - a[0]
        side = b[0] - a[0]
        side = side - axis * (side @ axis) / (axis @ axis)
        h = c[0] - a[0]
        r = (row - a[0]) @ side / (side @ side)
        v = (row - a[0]) @ h / (h @ h) / (1 + r)
        u = r * (1 + v * v) / (1 + v)
        d = (b - a) @ axis
        t = ((row - a[0]) @ axis - r * d[0]) / (axis @ axis + r * (d[1] - d[0]))
        param = np.stack([u, v, t], axis=1)
        if np.min([u, v, 1 - u - v, t, 1 - t]) <= 1.0e-10:
            raise ValueError("not strictly internal to prism")
        count = np.zeros(len(row), int)
        stress = np.empty((len(row), 3, 3))
        for cell, k in (
            [(child, None) for child in sec.children]
            if mode == "R"
            else [(sec, k) for k in pieces(sec, mode)]
        ):
            chart = cell.local(param) if mode == "R" else param
            if k is None:
                select = (chart[:, :2].min(1) > 1.0e-10) & (
                    chart[:, :2].sum(1) < 1 - 1.0e-10
                )
            else:
                corners = tet_vertices(k)
                b = (chart - corners[0]) @ np.linalg.inv(corners[1:] - corners[0])
                select = (b.min(1) > 1.0e-10) & (b.sum(1) < 1 - 1.0e-10)
            if not np.any(select):
                continue
            y, _, _, grad = evaluate(cell, chart[select], k)
            if abs(y - row[select]).max() > 1.0e-9:
                raise ValueError("wrong material location")
            stress[select] = constitutive(sol[cell.cols].T @ grad)
            count[select] += 1
        if not (count == 1).all():
            raise ValueError("mixed probe missing or tied")
        tensors.append(stress)
    return np.array(tensors)


def mixed(root, m, tags):
    parts = getattr(m, "parents", m.sectors)
    xyz, polar = stations(parts)
    np.testing.assert_array_equal(xyz, np.load(root / "sites.npz")["xyz"])
    old = controls()["xyz"]
    other, y, info = locate(m.s.mesh, old)
    if info["ties"] or set(other) & m.removed:
        raise ValueError("invalid far sites")
    for tag in tags:
        sol = np.load(root / (tag + ".npz"))["u"]
        if not np.isfinite(sol).all() or sol[~m.free].any():
            raise ValueError("invalid solution")
        field = Field(m.s, m.matrix @ sol)
        far = sample(field, other, y, old)
        near = rim_field(parts, tag[0], xyz, sol)
        np.savez_compressed(root / (tag + "-stress.npz"), near=near, far=far)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    if len(sys.argv) == 2:
        baseline(root)
    elif sys.argv[2].startswith("R"):
        from rim_split import Split

        mixed(root, Split(), sys.argv[2:])
    else:
        mixed(root, Mixed(), sys.argv[2:])
