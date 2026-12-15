"""Compare the two-level pocket field on the frozen FEM section."""

import json
from pathlib import Path
import sys
import numpy as np
from native_analysis.traction_jump import measure
from tutorial_pocket_maps import plot
from tutorial_pocket_section import grid, iga


def read(path):
    return json.loads(path.read_text())


def checks(folder, root):
    r = read(root / "result.json")
    data = measure(
        read(folder / "feature.json")["body"], r, read(folder / "job.json")["material"]
    )
    data.pop("faces")
    data.update({k: v for k, v in r.items() if k != "sampled_cells"})
    applied = np.array(r["applied_force_n"])
    data["imbalance"] = np.linalg.norm(
        applied + r["reaction_force_n"]
    ) / np.linalg.norm(applied)
    data["passed"] = bool(
        abs(r["free_dofs"] / 21912 - 1) <= 0.05
        and data["imbalance"] < 1e-6
        and r["relative_residual"] < 1e-8
        and data["max_u_jump_mm"] < 1e-10
    )
    (root / "checks.json").write_text(json.dumps(data, indent=2) + "\n")
    if not data["passed"]:
        raise ValueError("THB protocol check failed")


def render(folder, root, reference, out):
    y, z, p = grid()
    c = np.load(reference / "cut.npy")
    b = iga(folder, p, (root / "result.json").resolve()).reshape(y.shape)
    np.save(root / "cut.npy", b)
    a = iga(folder, p, "budget/result.json").reshape(y.shape)
    baseline = iga(folder, p).reshape(y.shape)
    mask = (abs(y - 4) <= 2) & (z >= 3.4) & np.isfinite(a + b + c + baseline)
    dofs = json.loads((reference / "metrics.json").read_bytes())["quarter_free"]
    plot(
        a,
        b,
        c,
        out,
        automatic="THB · 21,744 free DOFs",
        reference=f"FEM · {dofs:,} free DOFs (¼)",
        first="Uniform C¹ · 21,048 free DOFs",
        labels=("Uniform", "THB"),
    )
    data = {"points": int(mask.sum())}
    for key, v in [("C0", baseline), ("selective", a), ("THB", b)]:
        data[key] = np.percentile(abs(v[mask] - c[mask]), [50, 95, 100]).tolist()
    (root / "section.json").write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    folder, root, reference, out = map(Path, sys.argv[1:])
    checks(folder, root)
    render(folder, root, reference, out)
