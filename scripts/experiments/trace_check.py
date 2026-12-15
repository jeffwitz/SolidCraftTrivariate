"""One-sided independent verification, on a separate quadrature grid."""

from pathlib import Path
import numpy as np
import json, sys


def split_coverage(report, cuts, size, selected):
    """Count a coarse face only when all of its children were coupled."""
    parent = []
    cursor = 0
    while len(parent) < size:
        count = cuts.pop(len(parent), 1)
        if count <= 0 or count + len(parent) > size:
            raise ValueError("invalid cell partition")
        parent.extend([cursor] * count)
        cursor += 1
    if cuts:
        raise ValueError("unused split")
    original = {}
    new = []
    for item in report:
        a, b = item["first"], item["second"]
        active = frozenset((tuple(a), tuple(b))) in selected
        if parent[a[0]] == parent[b[0]]:
            new.append(active)
        else:
            group = frozenset((parent[f[0]], *f[1:]) for f in (a, b))
            original[group] = original.get(group, True) and active
    return dict(
        original=len(original),
        original_matched=sum(original.values()),
        introduced=len(new),
        introduced_matched=sum(new),
    )


def stress_offsets(body, solution, material):
    """Probe the open cell, keeping the side-specific result even at a seam."""
    from itertools import product
    from native_analysis.sample_nodal_fields import evaluate

    parents = {p["id"]: p for p in body["parents"]}
    offsets = [10.0**-i for i in range(2, 8)]
    points = np.concatenate(
        [np.array(list(product([e, 0.5, 1 - e], repeat=3))) for e in offsets]
    )
    values = []
    for c in solution["sampled_cells"]:
        vm = evaluate(
            parents[c["native_parent_id"]],
            c,
            points,
            material,
            stresses=True,
            point_cloud=True,
        )[2]
        values.append(vm.reshape(len(offsets), -1).max(1))
    return dict(
        offsets=offsets,
        max_mpa=np.max(values, axis=0).tolist(),
        cell=np.argmax(values, axis=0).tolist(),
    )


def check(folder, trial):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from native_analysis.traction_jump import measure

    def read(name):
        return json.loads((folder / (name + ".json")).read_bytes())

    body = read("feature")["body"]
    solution = read(trial)
    report = measure(body, solution, read("job")["material"], order=4)

    def key(a, b):
        return frozenset([tuple(a), tuple(b)])

    def stats(group):
        if not group:
            return None
        return dict(
            count=len(group),
            max_u_mm=max(x["max_u_jump_mm"] for x in group),
            peak_von_mises_jump_mpa=max(x["vm_jump_mpa"] for x in group),
            traction_rms_mpa=float(
                np.sqrt(
                    np.average(
                        [x["rms_mpa"] ** 2 for x in group],
                        weights=[x["area_mm2"] for x in group],
                    )
                )
            ),
        )

    sets = {
        name: {key(x[:3], x[3:]) for x in solution[name]}
        for name in ["verified_base_pairs", "sampled_extra_pairs"]
    }
    groups = {name: [] for name in [*sets, "remaining"]}
    for x in report["faces"]:
        identity = key(x["first"], x["second"])
        which = next((k for k in sets if identity in sets[k]), "remaining")
        groups[which].append(x)
    for k in sets:
        if len(sets[k]) != len(groups[k]):
            raise ValueError("unverified pair")
    summary = {k: stats(v) for k, v in groups.items()}
    summary["all"] = stats(report["faces"])
    path = folder / "cuts"
    cuts = {}
    if path.exists():
        for line in path.read_text().splitlines():
            i, a, b, c = map(int, line.split())
            cuts[i] = a * b * c
    summary["coverage"] = split_coverage(
        report["faces"], cuts, len(solution["sampled_cells"]), set.union(*sets.values())
    )
    summary["near_boundary"] = stress_offsets(body, solution, read("job")["material"])
    print(summary)
    (folder / (trial + "-audit.json")).write_text(
        json.dumps(summary, indent=2, allow_nan=False)
    )


if __name__ == "__main__":
    check(Path(sys.argv[1]), sys.argv[2])
