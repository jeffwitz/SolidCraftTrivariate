"""Paired THB and enriched FEM observations on the frozen material probes."""

import json
from pathlib import Path
import numpy as np
from physical_thb import evaluator
from compare import relative, peak, change, Y


def inspect(sol, job, source, path):
    sample = evaluator(sol)

    def vm(x):
        values = []
        for part in np.array_split(x.reshape(-1, 3), 1 + x.size // 60000):
            _, s = sample(part, job["material"])
            dev = s - np.trace(s, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
            values.append(np.sqrt(1.5 * np.sum(dev**2, axis=(1, 2))))
        return np.concatenate(values).reshape(x.shape[:-1])

    p = np.load(source / "probes.npz")
    fem = np.load(source / "P5-probes.npy")
    ref = json.loads((source / "P5.json").read_text())
    v = vm(p["xyz"])
    data = dict(
        energy=sol["strain_energy_n_mm"],
        dofs=sol["free_dofs"],
        fem_dofs=ref["free"],
        energy_error=abs(sol["strain_energy_n_mm"] / ref["energy"] - 1),
        profiles=[],
        cuts=[],
    )
    force = np.array(sol["applied_force_n"])
    data.update(
        q=sol["order"],
        load_q=sol["load_order"],
        samples=sol["samples"],
        residual=sol["relative_residual"],
        imbalance=np.linalg.norm(force + sol["reaction_force_n"])
        / np.linalg.norm(force),
        volume_error=abs(sol["volume_mm3"] / 166928.99022 - 1),
        area_error=abs(sol["area_mm2"] / 3066.94784 - 1),
    )
    fields = dict(profiles=v, dofs=data["dofs"], fem_dofs=data["fem_dofs"])
    for j, y in enumerate(Y):
        for i, d in enumerate([0.5, 1.0]):
            a, b = v[j, i], fem[j, i]
            xyz = p["xyz"][j, i]
            aa, bb = peak(a, xyz), peak(b, xyz)
            data["profiles"].append(
                dict(
                    y=y,
                    offset=d,
                    thb=aa,
                    fem=bb,
                    l2=relative(b, a),
                    same_tip=bool((aa["xyz"][0] < 10) == (bb["xyz"][0] < 10)),
                    **change(bb, aa),
                )
            )
        pic = np.load(source / f"P5-cut{j}.npz")
        x, z = np.meshgrid(pic["x"], pic["z"])
        f = pic["f"]
        mask = np.isfinite(f)
        xyz = np.column_stack([x[mask], np.full(mask.sum(), y), z[mask]])
        a = np.full_like(f, np.nan)
        a[mask] = vm(xyz)
        fields[f"cut{j}"] = a
        aa, bb = peak(a[mask], xyz), peak(f[mask], xyz)
        tips = []
        for sel in (xyz[:, 0] < 10, xyz[:, 0] >= 10):
            tips.append(
                dict(thb=peak(a[mask][sel], xyz[sel]), fem=peak(f[mask][sel], xyz[sel]))
            )
        data["cuts"].append(
            dict(
                y=y,
                tips=tips,
                thb=aa,
                fem=bb,
                l2=relative(f[mask], a[mask]),
                **change(bb, aa),
            )
        )
    data["passed"] = bool(
        data["energy_error"] <= 0.01
        and max(data["volume_error"], data["area_error"]) <= 0.001
        and max(data["residual"], data["imbalance"]) < 1.0e-8
        and all(
            r["l2"] <= 0.05
            and r["peak"] <= 0.05
            and (r["offset"] == 1 or (r["same_tip"] and r["movement_mm"] <= 0.75))
            for r in data["profiles"]
        )
        and all(r["peak"] <= 0.1 and r["movement_mm"] <= 0.75 for r in data["cuts"])
    )
    np.savez_compressed(str(path) + ".npz", **fields)
    Path(str(path) + ".json").write_text(
        json.dumps(data, allow_nan=False, indent=2) + "\n"
    )
    print(
        path,
        data["passed"],
        data["dofs"],
        "energy error",
        round(data["energy_error"], 6),
    )
    return data, v


if __name__ == "__main__":
    import sys

    result, job, source, path = map(Path, sys.argv[1:])
    inspect(json.loads(result.read_text()), json.loads(job.read_text()), source, path)
