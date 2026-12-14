"""One-sided stress samples grouped by geometric admission, without smoothing."""

import argparse, json
from pathlib import Path
import numpy as np
from check_rail_lift import sample, product, evaluate


def summary(study, result):
    solution = json.loads(result.read_text())
    rows = {
        int(i): list(map(float, data))
        for i, *data in (
            line.split() for line in solution["experimental_rail_rows"].splitlines()
        )
    }
    parents = {
        p["id"]: p
        for p in json.loads((study / "feature.json").read_text())["body"]["parents"]
    }
    material = json.loads((study / "job.json").read_text())["material"]
    offsets = [0.01, 0.001, 0.0001, 0.00001, 0.000001, 0.0000001]
    points = np.concatenate(
        [np.array(list(product([e, 0.5, 1 - e], repeat=3))) for e in offsets]
    )
    groups = {}
    for i, c in enumerate(solution["sampled_cells"]):
        p = parents[c["native_parent_id"]]
        _, vm = sample(p, c, points, material, rows.get(i))
        _, _, _, jac = evaluate(
            p,
            c,
            points,
            material,
            stresses=True,
            trace=True,
            point_cloud=True,
            field_weights=c["probe_weights"],
        )
        kind = (
            "lifted"
            if i in rows
            else "other_singular"
            if c["rails"] or c.get("singular_corners") or c.get("singular_vertex")
            else "other"
        )
        values = vm.reshape(len(offsets), -1)
        cond = np.linalg.cond(jac).reshape(values.shape)
        groups.setdefault(kind, []).append((i, values.max(axis=1), cond.max(axis=1)))

    def stats(group):
        ids, peaks, conditions = map(np.asarray, zip(*group))
        return dict(
            cells=len(ids),
            sampled_max_mpa=peaks.max(axis=0).tolist(),
            peak_cells=ids[peaks.argmax(axis=0)].tolist(),
            sampled_max_condition=conditions.max(axis=0).tolist(),
            condition_cells=ids[conditions.argmax(axis=0)].tolist(),
        )

    return dict(
        local_offsets=offsets,
        groups={k: stats(g) for k, g in groups.items()},
        all_cells=stats(sum(groups.values(), [])),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("study", type=Path)
    cli.add_argument("result", type=Path)
    print(json.dumps(summary(**vars(cli.parse_args())), allow_nan=False, indent=2))
