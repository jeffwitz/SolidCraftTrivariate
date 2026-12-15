"""Export the actual extended field without averaging neighbouring cells."""

import json, sys
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from trace_lift_check import sample
from native_result_view import export_result


def export(folder, name):
    source = folder / (name + ".json")
    feature = folder / "feature.json"
    job = folder / "job.json"
    parents = {p["id"]: p for p in json.loads(feature.read_bytes())["body"]["parents"]}
    sol = json.loads(source.read_bytes())
    cells = sol["sampled_cells"]
    plans = {int(k): v for k, v in sol.get("face_extensions",{}).items()}
    if sol.get("field_basis") == "experimental_physical_q2":
        from physical_grid import sampler, load_trial
        physical = sampler(load_trial(source))
    else:
        physical = None
        ids = {tuple(c["scalar_dofs"]): i for i, c in enumerate(cells)}
        if len(ids) != len(cells):
            raise ValueError("ambiguous cell")
    cached = {}

    def evaluate(parent, c, x, material, *, stresses, point_cloud):
        i = id(c) if physical else ids[tuple(c["scalar_dofs"])]
        key = (i, x.tobytes())
        if key not in cached:
            cached.clear()
            cached[key] = physical(c, x, material) if physical else sample(parents, cells, plans, i, x, material)
        xyz, u, s, _ = cached[key]
        if not stresses:
            return xyz, u
        nu = material["poisson"]
        hydro = np.trace(s, axis1=1, axis2=2)[:, None, None] * np.eye(3)
        eps = ((1 + nu) * s - nu * hydro) / material["young_mpa"]
        return eps, s, np.sqrt(1.5 * ((s - hydro / 3) ** 2).sum((1, 2)))

    with TemporaryDirectory(dir=folder) as tmp:
        (Path(tmp) / "result.json").hardlink_to(source)
        export_result(
            tmp,
            feature,
            job,
            "rust",
            output_path=source.with_suffix(".vtu"),
            extended_sampler=evaluate,
        )


if __name__ == "__main__":
    export(Path(sys.argv[1]), sys.argv[2])
