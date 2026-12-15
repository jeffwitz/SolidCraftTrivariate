"""Render the fixed tutorial cut directly from both displacement fields."""

import json
from pathlib import Path
import sys
import numpy as np
from native_analysis.sample_nodal_fields import evaluate


def candidates(points, vertices):
    lo, hi = vertices.min(0), vertices.max(0)
    if not lo[0] - 1e-10 <= points[0, 0] <= hi[0] + 1e-10:
        return np.array([], int)
    return np.flatnonzero(((points >= lo - 1e-10) & (points <= hi + 1e-10)).all(1))


def iga(folder, points, solution="h2.json", *, cell_values=None):
    def read(name):
        return json.loads((folder / name).read_text())

    parents = {p["id"]: p for p in read("feature.json")["body"]["parents"]}
    material = read("job.json")["material"]
    values = np.full(len(points), np.nan)
    for i, cell in enumerate(read(solution)["sampled_cells"]):
        parent = parents[cell["native_parent_id"]]

        def sample(t, **options):
            return evaluate(parent, cell, t, material, **options)

        vertices, _ = sample(np.linspace(0, 1, 5), stresses=False)
        ix = candidates(points, vertices.reshape(-1, 3))
        if not len(ix):
            continue
        t = np.full((len(ix), 3), 0.5)
        for _ in range(16):
            xyz, _, _, jac = sample(t, stresses=True, trace=True, point_cloud=True)
            delta = np.linalg.solve(jac, (points[ix] - xyz)[..., None])[..., 0]
            t = np.clip(t + delta, 1e-12, 1 - 1e-12)
            if np.max(abs(delta)) < 1e-11:
                break
        xyz, _ = sample(t, stresses=False, point_cloud=True)
        ok = np.linalg.norm(xyz - points[ix], axis=1) < 1e-10
        if ok.any():
            values[ix[ok]] = (
                sample(t[ok], stresses=True, point_cloud=True)[2]
                if cell_values is None
                else cell_values[i]
            )
    return values


def fem(folder, points, *, indexed=False):
    from skfem import MeshTet, Basis, ElementVector, ElementTetP2

    data = np.load(folder / "fem.npz")
    mesh = MeshTet(data["points"], data["cells"])
    # The gradient of an affine tetrahedron's P2 field is linear.
    basis = Basis(
        mesh, ElementVector(ElementTetP2()), quadrature=(np.eye(4)[1:], np.ones(4))
    )
    grad = basis.interpolate(data["u"]).grad.transpose(2, 3, 0, 1)
    values = np.full(len(points), np.nan)
    if indexed:
        from scipy.spatial import cKDTree

        tree = cKDTree(points)
    for i, verts in enumerate(mesh.p.T[mesh.t.T]):
        if indexed:
            lo, hi = verts.min(0), verts.max(0)
            if lo[0] > points[0, 0] + 1e-10 or hi[0] < points[0, 0] - 1e-10:
                continue
            ix = np.asarray(
                tree.query_ball_point(
                    (lo + hi) / 2, np.linalg.norm(hi - lo) / 2 + 1e-10
                ),
                dtype=int,
            )
        else:
            ix = candidates(points, verts)
        if not len(ix):
            continue
        bary = np.column_stack((points[ix], np.ones(len(ix)))) @ np.linalg.inv(
            np.column_stack((verts, np.ones(4)))
        )
        ok = bary.min(1) >= -1e-10
        g = np.einsum("ni,ijk->njk", bary[ok], grad[i])
        eps = (g + g.transpose(0, 2, 1)) / 2
        dev = (
            70000
            / 1.33
            * (eps - np.trace(eps, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3)
        )
        values[ix[ok]] = np.sqrt(1.5 * (dev**2).sum((1, 2)))
    return values


def grid():
    y, z = np.meshgrid((np.arange(400) + 0.5) / 50, (np.arange(360) + 0.5) / 50)
    points = np.column_stack((np.full(y.size, 4 + 1e-8), y.ravel(), z.ravel()))
    return y, z, points


def fields(folder):
    y, z, points = grid()
    a = iga(folder, points).reshape(y.shape)
    print(
        "IGA missing outside opening",
        np.isnan(a[(z < 5.4) | (abs(y - 4) > 1.063)]).sum(),
        flush=True,
    )
    np.save(folder / "section-iga.npy", a)
    b = fem(folder, points).reshape(y.shape)
    np.save(folder / "section-fem.npy", b)


def plot(folder, output):
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    a, b = [np.load(folder / f"section-{kind}.npy") for kind in ("iga", "fem")]
    delta = a - b
    print(
        "common samples, absolute difference percentiles",
        np.isfinite(delta).sum(),
        np.nanpercentile(abs(delta), [50, 90, 95, 99, 100]),
    )
    ink = "#153d37"
    plt.rcParams.update(
        {
            "text.color": ink,
            "axes.labelcolor": ink,
            "xtick.color": ink,
            "ytick.color": ink,
            "axes.edgecolor": "#92aea6",
            "font.size": 11,
        }
    )
    fig = plt.figure(figsize=(14, 5.6), facecolor="#fffdfa")
    diverge = LinearSegmentedColormap.from_list(
        "signed", ["#174a9e", "#faf7ec", "#b52d12"]
    )
    for i, (name, field) in enumerate(
        zip(
            ["IGA h2 · 21,912 free DOFs", "P2 FEM · 56,706 free DOFs", "Difference  ·  IGA − FEM"],
            [a, b, delta],
        )
    ):
        ax = fig.add_axes([0.051 + i * 0.326, 0.226, 0.286, 0.646], facecolor="#e2ece9")
        image = ax.imshow(
            field,
            origin="lower",
            extent=[0, 8, 0, 7.2],
            interpolation="nearest",
            cmap="viridis" if i < 2 else diverge,
            vmin=0 if i < 2 else -0.2,
            vmax=2 if i < 2 else 0.2,
        )
        ax.set_title(name, color=ink, weight="bold", pad=12)
        ax.set_xticks(range(0, 9, 2))
        ax.set_yticks([0, 2, 4, 6, 7.2])
        ax.set_xlabel("y (mm)", labelpad=1)
        if i == 0:
            ax.set_ylabel("z (mm)")
        ax.plot(3, 2.7, "o", ms=9, mfc="none", mec="white", mew=3)
        ax.plot(3, 2.7, "o", ms=9, mfc="none", mec=ink, mew=1.4)
        if i != 0:
            cb = fig.colorbar(
                image,
                cax=fig.add_axes(
                    [
                        0.051 if i == 1 else 0.703,
                        0.091,
                        0.612 if i == 1 else 0.286,
                        0.026,
                    ]
                ),
                orientation="horizontal",
                extend="max" if i == 1 else "both",
                ticks=np.linspace(0, 2, 9) if i == 1 else np.linspace(-0.2, 0.2, 5),
            )
            cb.set_label(
                "von Mises stress (MPa)" if i == 1 else "Signed difference (MPa)",
                labelpad=1,
            )
    fig.savefig(output, dpi=180, bbox_inches="tight", pad_inches=0.2)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    fields(folder)
    plot(folder, sys.argv[2])
