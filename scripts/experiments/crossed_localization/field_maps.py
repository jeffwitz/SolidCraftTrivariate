"""Replot the crossed-cut archive on the original FEM stations, without recovery."""

import os
import gzip
import io
import lzma
from zipfile import ZipFile
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from affine_space import basis, evaluate_field
from native_analysis.sample_nodal_fields import evaluate
from physical_thb import evaluator

RESULTS = Path(__file__).resolve().parents[3] / "docs/results"


def checked(path, expected):
    data = path.read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"Different historical input: {path}")
    return data


def locate(cells, points):
    """Newton in temporary coordinates, with a forward check on each station."""
    remaining = np.ones(len(points), bool)
    for i, cell in enumerate(cells):
        net = np.asarray(cell["field_xyz"])
        pad = np.ptp(net, axis=0) / 10 + 1e-10
        inside = ((points >= net.min(0) - pad) & (points <= net.max(0) + pad)).all(1)
        indices = np.flatnonzero(remaining & inside)
        for start in range(0, len(indices), 8192):
            idx = indices[start : start + 8192]
            xi = np.full((len(idx), 3), 0.5)
            for _ in range(40):
                val, _, jac = basis(cell, xi)
                error = points[idx] - val @ net
                done = np.linalg.norm(error, axis=1) < 1e-10
                if done.any():
                    remaining[idx[done]] = False
                    yield i, idx[done], xi[done]
                if done.all():
                    break
                idx, xi = idx[~done], xi[~done]
                step = np.linalg.solve(jac[~done], error[~done, :, None])[:, :, 0]
                new = np.clip(xi + step, 1e-13, 1 - 1e-13)
                moving = (new != xi).any(1)
                if not moving.any():
                    break
                idx, xi = idx[moving], new[moving]
    if remaining.any():
        raise ValueError(
            f"Unlocated stations: {remaining.sum()}, first {points[remaining][0]}"
        )


def mises(stress):
    dev = stress - np.trace(stress, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
    return np.sqrt(1.5 * (dev**2).sum((1, 2)))


def section(data, parents, mat, fitted, native, enriched, thb):
    x, z = np.meshgrid(data["x"], data["z"])
    mask = np.isfinite(data["f"])
    xyz = np.column_stack((x[mask], np.full(mask.sum(), data["y"]), z[mask]))
    vm = np.full((4, len(xyz)), np.nan)
    for i, rows, xi in locate(native, xyz):
        for j, cells in enumerate([native, enriched]):
            pos, _, stress, _ = evaluate_field(
                cells[i], xi, mat, stresses=True, trace=True
            )
            np.testing.assert_allclose(pos, xyz[rows], atol=2e-10, rtol=0)
            vm[j, rows] = mises(stress)
        cell = fitted[i]
        pos, _, stress, _ = evaluate(
            parents[cell["native_parent_id"]],
            cell,
            xi,
            mat,
            stresses=True,
            trace=True,
            point_cloud=True,
        )
        np.testing.assert_allclose(pos, xyz[rows], atol=2e-10, rtol=0)
        vm[2, rows] = mises(stress)
    for start in range(0, len(xyz), 12000):
        part = slice(start, start + 12000)
        vm[3, part] = mises(thb(xyz[part], mat)[1])
    if not np.isfinite(vm).all() or not np.array_equal(mask, np.isfinite(data["q"])):
        raise ValueError("Missing or non-finite section data")
    values = np.full((4, *mask.shape), np.nan)
    values[:, mask] = vm
    return dict(
        data,
        native=values[0],
        enriched=values[1],
        polynomial=values[2],
        adaptive=values[3],
    )


def sample(source, fem, solved, out):
    feature = json.loads(
        checked(
            source / "feature.json",
            "64a38bb01fa67c2da6517b81360361959d0a5316b2637506dc2607e2a2af6e81",
        )
    )
    job = json.loads(
        checked(
            source / "job.json",
            "e9de39e88acfbf60987008463b3a9d47f82814e4629ec7d3d9c24bf985954f3f",
        )
    )
    native = json.loads(
        checked(
            source / "native-balanced1.0-rail-smooth8.json",
            "9bb7e262231cbea7eb25c0176645ac64ffe2da197d8e00c74056d32eaa085e71",
        )
    )
    enriched = json.loads(
        checked(
            source / "balanced1.0-rail-smooth12.json",
            "c042e549297f2f20530278f08a3538922294c444e52c61a5568a38f62a37615d",
        )
    )
    thb = json.loads(
        gzip.decompress(
            checked(
                RESULTS / "adaptive-grid/result.json.gz",
                "01cda4db8c7d358a4ed050b09818ebf635a17ba42d30b4f4ddb93a93a74f1f89",
            )
        )
    )
    fitted = json.loads(solved.read_bytes())
    if (fitted["field_basis"], fitted["q"], fitted["free_dofs"]) != (
        "polynomial_Q2_selective_C1",
        16,
        8625,
    ):
        raise ValueError("Expected the archived fitted Q2 test configuration")
    if [m["free_dofs"] for m in (native, enriched, thb)] != [16881, 29112, 80469]:
        raise ValueError("Changed displacement spaces")
    cells = [m["sampled_cells"] for m in (fitted, native, enriched)]
    for a, b, c in zip(*cells, strict=True):
        if any(a[k] != b[k] or b[k] != c[k] for k in ("native_parent_id", "domain")):
            raise ValueError("Mismatched fitted domains")
    parents = {p["id"]: p for p in feature["body"]["parents"]}
    reference = {
        k: h
        for h, k in (
            s.split()
            for s in (RESULTS / "physical-thb/fem.sha256").read_text().splitlines()
        )
    }
    field = evaluator(thb)
    out.mkdir(parents=True, exist_ok=True)
    for j in range(2):
        name = f"P5-cut{j}.npz"
        checked(fem / name, reference[name])
        data = section(np.load(fem / name), parents, job["material"], *cells, field)
        print(j, [(k, float(np.nanmax(v))) for k, v in data.items()], flush=True)
        np.savez(out / f"section{j}.npz", **data)


def seam(source, fem, solved, out):
    """Trace both neighbours at identical material points on the recorded C0 seam."""
    from profiles import load
    from native_analysis.traction_jump import face_pairs

    body = json.loads((source / "feature.json").read_bytes())["body"]
    mat = json.loads((source / "job.json").read_bytes())["material"]
    fitted = json.loads(solved.read_bytes())["sampled_cells"]
    cells = [
        json.loads((source / name).read_bytes())["sampled_cells"]
        for name in (
            "native-balanced1.0-rail-smooth8.json",
            "balanced1.0-rail-smooth12.json",
        )
    ]
    # The pair was identified by the 12 x 12 screen, never used in field selection.
    first, second, orientation, _ = next(
        p for p in face_pairs(body, fitted) if (p[0][0], p[1][0]) == (549, 569)
    )
    if (first[1:], second[1:]) != ((0, 1), (0, 0)) or any(orientation.values()):
        raise ValueError("The archived face correspondence changed")
    parents = {p["id"]: p for p in body["parents"]}
    n = 192
    uv = (np.arange(n) + 0.5) / n
    st = np.stack(np.meshgrid(uv, uv), -1).reshape(-1, 2)
    ref = None
    data = {}
    for side, (i, k, t) in zip("AB", (first, second)):
        xi = np.insert(st, k, t, axis=1)
        cell = fitted[i]
        p = parents[cell["native_parent_id"]]
        x, _, s, _ = evaluate(
            p, cell, xi, mat, stresses=True, trace=True, point_cloud=True
        )
        if ref is None:
            ref = x
        np.testing.assert_allclose(x, ref, rtol=0, atol=2e-10)
        data["polynomial" + side] = mises(s)
        for label, cs in zip(("native", "enriched"), cells):
            x, _, s, _ = evaluate_field(cs[i], xi, mat, stresses=True, trace=True)
            np.testing.assert_allclose(x, ref, rtol=0, atol=2e-10)
            data[label + side] = mises(s)
    thb = evaluator(
        json.loads(
            gzip.decompress((RESULTS / "adaptive-grid/result.json.gz").read_bytes())
        )
    )
    data["adaptive"] = mises(thb(ref, mat)[1])
    checked(
        fem / "P5.npy",
        "615814d55d6a018783e56e44e4102dbac97ff8a4b1a1a7d9cbff8c60699f7238",
    )
    checked(
        fem / "L5.msh",
        "995908756d0920fee0ad935f02f2a6c25e2829b13715f8c2c734b6b24d423d6a",
    )
    cwd = Path.cwd()
    try:
        os.chdir(fem)
        data["f"] = load("P5")(ref)
    finally:
        os.chdir(cwd)
    for k, v in data.items():
        print(k, v.min(), v.max(), flush=True)
        if not (np.isfinite(v) & (v > 0)).all():
            raise ValueError("invalid log plot")
    np.savez(out / "seam.npz", **{k: v.reshape(n, n) for k, v in data.items()})


def include_trials(folder, trials):
    """Preserve the two failed pilot states separately from accepted results."""
    for name in ("section0", "section1", "seam"):
        path = folder / f"{name}.npz"
        fields = dict(np.load(path))
        for file, key, count in zip(
            trials, ("raw_base", "raw_thb"), (20703, 80472), strict=True
        ):
            with np.load(file) as pilot:
                if int(pilot["free"]) != count:
                    raise ValueError("Unexpected chart pilot")
                if name == "seam":
                    for side in "AB":
                        fields[key + side] = pilot[side]
                else:
                    fields[key] = pilot[name]
        np.savez(path, **fields)


def pack(folder, destination):
    """Compact display data only. Keep coordinates and material masks exact."""
    arrays = {}
    for name in ("section0", "section1", "seam"):
        with np.load(folder / f"{name}.npz") as data:
            mask = np.isfinite(data["f"])
            arrays[f"{name}/mask"] = mask
            for key, value in data.items():
                if value.ndim == 2:
                    np.testing.assert_array_equal(np.isfinite(value), mask)
                    q = np.rint(
                        np.where(mask, value, 0) * (1e5 if name == "seam" else 1e4)
                    )
                    # Avoid a second rounding when printing the extremal value.
                    peak = np.nanargmax(value)
                    if np.count_nonzero(q == q.flat[peak]) != 1:
                        raise ValueError(
                            f"Display precision cannot separate maxima of {key}"
                        )
                    arrays[f"{name}/{key}_peak"] = value.flat[peak]
                    for axis in (1, 0):
                        q = np.diff(q, axis=axis, prepend=0)
                    value = q.astype("<i8" if name == "seam" else "<i4")
                    np.testing.assert_array_equal(q, value)
                arrays[f"{name}/{key}"] = value
    buf = io.BytesIO()
    np.savez(buf, **arrays)
    destination.write_bytes(lzma.compress(buf.getvalue(), preset=5))


def rasters(folder):
    """Read either the original section samples or the portable display copy."""
    names = ("section0", "section1", "seam")
    if folder.is_dir():
        return {name: dict(np.load(folder / f"{name}.npz")) for name in names}
    result = {name: {} for name in names}
    with np.load(io.BytesIO(lzma.decompress(folder.read_bytes()))) as archive:
        for path, value in archive.items():
            name, key = path.split("/")
            if key == "mask" or key.endswith("_peak"):
                continue
            if value.ndim == 2:
                value = value.cumsum(0, dtype=np.int64).cumsum(1) / (
                    1e5 if name == "seam" else 1e4
                )
                value[~archive[f"{name}/mask"]] = np.nan
                value.flat[np.nanargmax(value)] = archive[f"{path}_peak"].item()
            result[name][key] = value
    return result


def plot_sections(fields, images, delta=False, pilots=False):
    from matplotlib import pyplot as plt
    from figures import palette, ink, green, gray, paper

    methods = [
        ("f", "FEM   ·   P2 + local P3", 995340),
        ("native", "Fitted IGA   ·   native degrees", 16881),
        ("enriched", "Fitted IGA   ·   enriched", 29112),
        ("polynomial", "Fitted polynomial Q2", 8625),
        ("q", "Immersed   ·   uniform C¹", 14316),
        ("adaptive", "Immersed   ·   C¹ THB", 80469),
    ]
    if pilots:
        methods = [
            methods[0],
            ("raw_base", "Fitted C⁰   ·   pilot", 20703),
            ("raw_thb", "Chart THB   ·   pilot", 80472),
            methods[-1],
        ]
        title = "Chart-local refinement   /   diagnostic only"
        subtitle = "Rows 2 and 3 fail the residual check   ·   von Mises (MPa)    /    common 0–16 MPa scale"
        filename = "field-pilots.png"
    elif delta:
        methods = methods[1:]
        title = "Signed difference from FEM"
        subtitle = "von Mises (MPa)    /    field minus FEM    /    red is higher, blue is lower"
        filename = "field-differences.png"
    else:
        title = "One part, six displacement spaces"
        subtitle = "von Mises (MPa)    /    0.05 mm pitch    /    rings mark the largest sample in each window"
        filename = "field-sections.png"
    height = 2.55 * len(methods) + 2.53
    fig = plt.figure(figsize=(14, height))
    fig.text(
        0.045,
        1 - 0.48 / height,
        title,
        size=24,
        weight="bold",
    )
    fig.text(
        0.045,
        1 - 0.84 / height,
        subtitle,
        size=14,
        color=gray,
    )
    for col in range(2):
        data = fields[f"section{col}"]
        x, z = data["x"], data["z"]
        left = 0.055 + 0.486 * col
        fig.text(
            left,
            1 - 1.3 / height,
            f"Y = {float(data['y']):g} mm",
            size=17,
            weight="bold",
            color=green,
        )
        for i, (k, name, count) in enumerate(methods):
            v = data[k] - data["f"] if delta else data[k]
            bottom = 1 - (3.86 + 2.55 * i) / height
            ax = fig.add_axes([left, bottom, 0.414, 2.13 / height])
            im = ax.imshow(
                v,
                origin="lower",
                extent=[
                    x.min() - 0.025,
                    x.max() + 0.025,
                    z.min() - 0.025,
                    z.max() + 0.025,
                ],
                cmap="RdBu_r" if delta else palette,
                interpolation="nearest",
                vmin=-14 if delta else 0,
                vmax=14 if delta else 16,
            )
            r, c = np.unravel_index(np.nanargmax(abs(v)), v.shape)
            if not delta:
                for color, width in [(ink, 3.8), (paper, 1.8)]:
                    ax.plot(
                        x[c],
                        z[r],
                        marker="o",
                        mfc="none",
                        mec=color,
                        mew=width,
                        ms=9,
                        clip_on=False,
                    )
            ax.tick_params(labelbottom=i == len(methods) - 1, labelsize=11)
            ax.set_yticks([25, 30, 35, 40])
            if i == len(methods) - 1:
                ax.set_xlabel("X (mm)", fontsize=12)
            if i == 0:
                ax.set_ylabel("Z (mm)")
            ax.set_title(f"{name}    /    {count:,} free", loc="left", size=13, pad=7)
            ax.set_title(
                f"|Δ| {abs(v[r, c]):.2f}" if delta else f"{v[r, c]:.2f} MPa",
                loc="right",
                color=green,
                size=13,
                pad=7,
            )
    cb = fig.colorbar(
        im,
        cax=fig.add_axes([0.245, 0.36 / height, 0.51, 0.145 / height]),
        orientation="horizontal",
        ticks=[-14, -7, 0, 7, 14] if delta else [0, 4, 8, 12, 16],
    )
    cb.ax.tick_params(labelsize=12)
    fig.text(
        0.065,
        0.36 / height,
        "Difference (MPa)" if delta else "von Mises (MPa)",
        size=13,
        weight="bold",
    )
    fig.savefig(images / filename, dpi=164)
    plt.close(fig)


def plot_seam(fields, images):
    from matplotlib import pyplot as plt
    from matplotlib.colors import LogNorm
    from figures import palette, green, gray

    data = fields["seam"]
    fig = plt.figure(figsize=(14, 9.3))
    fig.text(
        0.045, 0.94, "One internal face, two stress traces", size=24, weight="bold"
    )
    fig.text(
        0.045,
        0.896,
        "Same material points   /   von Mises (MPa)   /   logarithmic scale   /   192 × 192 interior stations",
        size=14,
        color=gray,
    )
    for col, (name, k, count) in enumerate(
        [
            ("Fitted IGA", "native", 16881),
            ("Enriched IGA", "enriched", 29112),
            ("Fitted polynomial", "polynomial", 8625),
            ("FEM and THB", None, None),
        ]
    ):
        left = 0.055 + 0.242 * col
        fig.text(left, 0.837, name, size=16, weight="bold", color=green)
        for row in range(2):
            bottom = 0.49 - 0.36 * row
            key = k + "AB"[row] if k else ("f", "adaptive")[row]
            v = data[key]
            label = (
                f"Side {'AB'[row]}  ·  {count:,} free"
                if k
                else ("FEM  ·  995,340 free", "Immersed THB  ·  80,469 free")[row]
            )
            ax = fig.add_axes([left, bottom, 0.194, 0.292])
            im = ax.imshow(
                v,
                origin="lower",
                extent=[0, 1, 0, 1],
                interpolation="nearest",
                cmap=palette,
                norm=LogNorm(0.1, 1e5),
            )
            ax.set_title(label, loc="left", size=13, pad=8)
            ax.set_xticks([0, 0.5, 1])
            ax.set_yticks([0, 0.5, 1])
            ax.tick_params(labelbottom=row == 1, labelleft=col == 0, labelsize=11)
            if col == 0:
                ax.set_ylabel("t", rotation=0, labelpad=10)
            fig.text(
                left,
                bottom - 0.025 if row == 0 else bottom - 0.05,
                f"Range   {v.min():.2f} – {v.max():,.2f}",
                size=12,
                color=gray,
            )
    fig.text(0.046, 0.016, "MPa", weight="bold", size=13)
    cb = fig.colorbar(
        im, cax=fig.add_axes([0.138, 0.027, 0.75, 0.014]), orientation="horizontal"
    )
    cb.set_ticks(
        [0.1, 1, 10, 100, 1000, 10000, 100000],
        labels=["0.1", "1", "10", "100", "1,000", "10,000", "100,000"],
    )
    cb.ax.tick_params(labelsize=11, pad=2)
    fig.savefig(images / "field-seam.png", dpi=155)
    plt.close(fig)


def zoom(fields, images):
    """Show the effect of physical THB without changing the observation windows."""
    from matplotlib import pyplot as plt
    from figures import palette, ink, green, gray, paper

    transverse = json.loads(
        gzip.decompress(
            checked(
                RESULTS / "physical-thb/result.json.gz",
                "c650a2d7027dda44c28387638e20621fdf8b688432494108f576d89d25236401",
            )
        )
    )
    sample_thb = evaluator(transverse)
    with ZipFile(RESULTS / "crossed-localization/inputs.zip") as archive:
        mat = json.loads(archive.read("job.json"))["material"]
    fig = plt.figure(figsize=(14, 15))
    fig.text(0.045, 0.963, "What changes after THB refinement?", size=24, weight="bold")
    fig.text(
        0.045,
        0.932,
        "5 mm windows    /    common 0–16 MPa scale    /    rings locate the maximum inside each window",
        size=14,
        color=gray,
    )
    for col in range(4):
        data = fields[f"section{col // 2}"]
        x, z = data["x"], data["z"]
        y = float(data["y"])
        tip = col % 2
        cx, cz = [(-10, 33), (32, 31)][tip]
        xi = np.flatnonzero(abs(x - cx) < 2.51)
        zi = np.flatnonzero(abs(z - cz) < 2.51)
        ind = np.ix_(zi, xi)
        f = data["f"][ind]
        a = data["adaptive"][ind]
        mask = np.isfinite(f)
        X, Z = np.meshgrid(x[xi], z[zi])
        xyz = np.column_stack((X[mask], np.full(mask.sum(), y), Z[mask]))
        tr = np.full_like(f, np.nan)
        tr[mask] = mises(sample_thb(xyz, mat)[1])
        left = 0.055 + 0.241 * col
        if not tip:
            fig.text(left, 0.892, f"Y = {y:g} mm", color=green, size=17, weight="bold")
        fig.text(left, 0.863, ("Left tip", "Right tip")[tip], size=14, color=gray)
        rows = [
            ("FEM · 995,340", f),
            ("Uniform · 14,316", data["q"][ind]),
            ("Transverse · 65,970", tr),
            ("Adaptive · 80,469", a),
        ]
        for row, (label, v) in enumerate(rows):
            bottom = 0.659 - 0.204 * row
            ax = fig.add_axes([left, bottom, 0.186, 0.1736])
            im = ax.imshow(
                v,
                origin="lower",
                extent=(cx - 2.525, cx + 2.525, cz - 2.525, cz + 2.525),
                cmap=palette,
                interpolation="nearest",
                vmin=0,
                vmax=16,
            )
            r, c = np.unravel_index(np.nanargmax(v), v.shape)
            for color, width in [(ink, 3.8), (paper, 1.8)]:
                ax.plot(
                    X[r, c],
                    Z[r, c],
                    marker="o",
                    mfc="none",
                    mec=color,
                    mew=width,
                    ms=9,
                    clip_on=False,
                )
            ax.set_title(label, loc="left", size=12, pad=6)
            ax.set_title(f"{v[r, c]:.2f}", loc="right", color=green, size=12, pad=6)
            ax.set_yticks([cz - 2, cz, cz + 2])
            ax.set_xticks([cx - 2, cx, cx + 2])
            ax.tick_params(labelbottom=row == 3, labelsize=11)
            if col == 0:
                ax.set_ylabel("Z (mm)")
            if row == 3 and col == 0:
                ax.set_xlabel("X (mm)", labelpad=1)
    fig.text(0.245, 0.012, "von Mises (MPa)", size=13, weight="bold")
    fig.colorbar(
        im,
        cax=fig.add_axes([0.44, 0.02, 0.41, 0.009]),
        orientation="horizontal",
        ticks=[0, 4, 8, 12, 16],
    )
    fig.savefig(images / "field-thb.png", dpi=154)
    plt.close(fig)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument(
        "--sample", nargs=3, type=Path, metavar=("RATIONAL", "FEM", "Q2_RESULT")
    )
    parser.add_argument("--pack", type=Path, help="write the display archive")
    parser.add_argument(
        "--images", type=Path, default=RESULTS.parent.parent / "build/field-maps"
    )
    parser.add_argument("--trials", type=Path, nargs=2, metavar=("C0", "THB"))
    args = parser.parse_args()
    os.environ.setdefault("A", str(args.sample[0] if args.sample else args.folder))
    if args.sample:
        sample(*args.sample, args.folder)
        seam(*args.sample, args.folder)
    if args.trials:
        include_trials(args.folder, args.trials)
    if args.pack:
        pack(args.folder, args.pack)
    fields = rasters(args.folder)
    args.images.mkdir(parents=True, exist_ok=True)
    plot_sections(fields, args.images, False)
    plot_sections(fields, args.images, True)
    if "raw_thb" in fields["section0"]:
        plot_sections(fields, args.images, pilots=True)
    plot_seam(fields, args.images)
    zoom(fields, args.images)
