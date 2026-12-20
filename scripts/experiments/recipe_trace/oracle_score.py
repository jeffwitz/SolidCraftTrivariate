"""Both FEM pairs and the cross comparison, at both complete panels."""

from pathlib import Path
import sys
import json
from hashlib import sha256
import numpy as np
from axial_score import RESULTS, compare, data


PANELS = ("old", "fresh")
GROUPS = (
    "band-layers",
    "end-layers",
    "band-plug",
    "end-plug",
    "band-adjacent",
    "end-adjacent",
    "band-wall",
    "end-wall",
)


def groups(sites, panel, panels=PANELS):
    g, t = sites["group"], sites["panel"]
    if len(g) != 1632 * len(panels) or set(t) != set(panels) or set(g) != set(GROUPS):
        raise ValueError("incomplete panel")
    for key in GROUPS:
        m = (g == key) & (t == panel)
        n = 4 if key.startswith("end") else 13
        if m.sum() != 16 * n * (3 if key.endswith("layers") else 1):
            raise ValueError((key, m.sum()))
        yield key, m


def controls(root, load, size=3264):
    old = np.load(root / "fem.npz")
    f = {f"L{k}": (old[load + k], old[load + k + "u"]) for k in "45"}
    for label in ("N0", "N1"):
        v = np.load(root / (label + load + ".npz"))
        np.testing.assert_array_equal(v["xyz"], old["xyz"])
        f[label] = v["near"], v["u"]
    for a, b in f.values():
        if (
            a.shape != (size, 3, 3)
            or b.shape != (size, 3)
            or not np.isfinite(a).all()
            or not np.isfinite(b).all()
        ):
            raise ValueError("incomplete field")
    return f


def whole(root, load):
    prior = data(RESULTS / "axial-floor-fem/scores.json")[load]["fem"]
    values = {"L5": prior}
    selection = {
        r["tag"]: r for r in data(root / "selection.json").values() if "tag" in r
    }
    for k in ("N0", "N1"):
        s = data(root / (k + ".json"))
        a = s[load]
        if (
            s["mesh_sha256"] != selection[k]["mesh_sha256"]
            or a["free"] > 1100000
            or a["peak_KiB"] > 15 * 1024**2
        ):
            raise ValueError((k, "solver"))
        if (
            s["min_barycentric"] <= 1.0e-10
            or s["max_inverse_mm"] >= 1.0e-6
            or not max(a[i] for i in ("residual", "imbalance", "work", "trace_error"))
            < 1.0e-8
        ):
            raise ValueError((k, "numerical"))
        values[k] = a["energy"] if load == "P" else abs(a["reaction"])
    delta = {
        a + "_" + b: abs(values[a] / values[b] - 1)
        for a, b in (("N0", "L5"), ("N1", "L5"), ("N0", "N1"))
    }
    return dict(response=values, delta=delta, accepted=max(delta.values()) < 0.005)


def panel_comparison(sites, fields, dia, panel):
    groups_out = {}
    for group, m in groups(sites, panel):
        xyz = sites["xyz"][m]
        rows = {}
        for load, f in fields.items():
            rows[load] = {}
            for k, a, b in [
                ("old", "L4", "L5"),
                ("new", "N0", "N1"),
                ("cross", "L5", "N1"),
            ]:
                rows[load][k] = compare(
                    f[a][0][m], f[b][0][m], f[a][1][m], f[b][1][m], xyz
                )
        groups_out[group] = dict(
            count=len(xyz),
            diameter={
                lab: np.quantile(d[m], [0, 0.5, 1]).tolist() for lab, d in dia.items()
            },
            **rows,
        )
    results = {}
    for k in ["old", "new", "cross"]:
        x = [v[load][k]["tensor"] for v in groups_out.values() for load in "PU"]
        results[k] = dict(
            resolved=sum(a <= 0.05 for a in x),
            median=float(np.median(x)),
            maximum=max(x),
        )
    return dict(
        groups=groups_out,
        spread=results,
        improved=results["new"]["resolved"] > results["old"]["resolved"]
        and results["new"]["median"] < results["old"]["median"],
    )


def score(root):
    sites = np.load(root / "sites.npz")
    np.testing.assert_array_equal(np.load(root / "fem.npz")["xyz"], sites["xyz"])
    old = np.load(RESULTS / "axial-floor-fem/fem.npz")
    for k, v in np.load(root / "fem.npz").items():
        np.testing.assert_allclose(v[: len(old[k])], old[k], atol=1.0e-8, rtol=0)
    dia = {k: np.load(root / (k + "-diameter.npy")) for k in ("N0", "N1")}
    fields = {load: controls(root, load) for load in "PU"}
    return dict(
        whole={load: whole(root, load) for load in "PU"},
        panels={p: panel_comparison(sites, fields, dia, p) for p in PANELS},
    )


def archive(path, x, check):
    s = json.dumps(x, indent=2, allow_nan=False) + "\n"
    if check:
        if path.read_text() != s:
            raise ValueError(f"{path} replay drift")
    else:
        path.write_text(s)
    print(path.name, sha256(s.encode()).hexdigest())


if __name__ == "__main__":
    root = Path(sys.argv[1])
    results = score(root)
    archive(root / "scores.json", results, "--check" in sys.argv)
    print(results["whole"])
    for p, r in results["panels"].items():
        print(p, r["spread"], r["improved"])
        for group, g in r["groups"].items():
            print(
                group,
                " ".join(
                    "%.2f" % (100 * g[load][k]["tensor"])
                    for load in "PU"
                    for k in ["old", "new", "cross"]
                ),
                [round(x[1], 3) for x in g["diameter"].values()],
            )
