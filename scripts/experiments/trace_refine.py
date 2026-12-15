"""Conforming directional splits on connected, unlifted sheets."""

from pathlib import Path
import json, sys
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from trace_jets import face_pairs


def sheets(body, cells):
    edges = []
    for (i, a, _), (j, k, _), o, _ in face_pairs(body, cells):
        x = [t for t in range(3) if t != a]
        y = [t for t in range(3) if t != k]
        for u, v in zip(x, y[::-1] if o.get("swap") else y):
            edges.append((3 * i + u, 3 * j + v))
    n = 3 * len(cells)
    graph = coo_matrix(
        (np.ones(len(edges)), tuple(zip(*edges)) if edges else ([], [])), shape=(n, n)
    )
    labels = connected_components(graph, directed=False)[1].reshape(-1, 3)
    blocked = [
        i
        for i, c in enumerate(cells)
        if c["rails"]
        or c.get("singular_corners")
        or c.get("singular_vertex")
        or any(w != 1 for w in c["field_weights"])
    ]
    forbidden = set(labels[blocked].ravel())
    return labels, forbidden


def prepare(root, out, count):
    b = json.loads((root / "feature.json").read_bytes())["body"]
    c = json.loads((root / "result.json").read_bytes())["sampled_cells"]
    labels, blocked = sheets(b, c)
    # Rank by the largest physical chord in each directional sheet.
    from native_analysis.sample_nodal_fields import evaluate

    lengths = {}
    parents = {p["id"]: p for p in b["parents"]}
    for i, cell in enumerate(c):
        xyz, _ = evaluate(
            parents[cell["native_parent_id"]],
            cell,
            np.array([0.0, 1.0]),
            {},
            stresses=False,
        )
        for j, k in enumerate(labels[i]):
            if k not in blocked:
                lengths[k] = max(
                    lengths.get(k, 0.0),
                    np.linalg.norm(np.diff(xyz, axis=j), axis=-1).max(),
                )
    parts = {k: 1 for k in lengths}
    sizes = np.bincount(labels.ravel())
    if count < 0 or (count and not lengths):
        raise ValueError("invalid or infeasible h request")
    for _ in range(count):
        k = max(parts, key=lambda k: lengths[k] * np.sqrt(sizes[k]) / parts[k])
        parts[k] += 1
        if parts[k] > 32:
            raise ValueError("directional split exceeds trial budget")
    print(
        [
            (int(k), float(lengths[k]), v, int((labels == k).sum()))
            for k, v in parts.items()
            if v > 1
        ]
    )
    out.mkdir(exist_ok=False)
    mapping = {}
    total = 0
    with (out / "cuts").open("x") as stream:
        for i, line in enumerate(labels):
            mapping[i] = total
            split = [parts.get(k, 1) for k in line]
            if max(split) > 1:
                print(total, *split, file=stream)
            total += int(np.prod(split))
    for f in ("layers", "network"):
        with (out / f).open("x") as stream:
            for r in (root / f).read_text().splitlines():
                i, *rest = r.split()
                print(mapping[int(i)], *rest, file=stream)
    job = json.loads((root / "job.json").read_bytes())
    job["plan"]["max_cells"] = max(job["plan"]["max_cells"], total)
    (out / "job.json").write_text(json.dumps(job))
    (out / "feature.json").write_bytes((root / "feature.json").read_bytes())
    print(total)


if __name__ == "__main__":
    prepare(Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]))
