"""One fixed, geometry-driven THB extension of the archived jump hierarchy."""

from pathlib import Path
import sys
import json
from time import perf_counter
import numpy as np
from elastic import solve
from maps import geometry
from space import load, Space, face, ROOT
from compare import data

PREVIOUS = ROOT / "docs/results/recipe-field"


def turning(net, side):
    a, i = side
    s = np.linspace(0, 1, 5)
    t = np.column_stack((s, np.full_like(s, 0.5)))
    coords = np.insert(np.vstack((t, t[:, ::-1])), a, float(i), axis=1)
    _, j = geometry(net, coords)
    v = np.cross(j[:, :, (a + 1) % 3], j[:, :, (a + 2) % 3])
    v /= np.linalg.norm(v, axis=1)[:, None]
    h = v.reshape(2, -1, 3)
    p, q = h[:, :-1], h[:, 1:]
    return (
        np.arctan2(np.linalg.norm(np.cross(p, q), axis=-1), (p * q).sum(-1))
        .sum(1)
        .max()
    )


def ranking(mesh, old):
    rows = []
    for e in np.flatnonzero(old == 2):
        turns = [
            turning(mesh.nets[e], s)
            for s, k in mesh.tags[e].items()
            if k in ("through", "lateral")
        ]
        if turns and max(turns) >= np.pi / 12:
            rows.append((int(e), float(max(turns))))
    return sorted(rows, key=lambda row: (-round(row[1], 12), row[0]))


def grade(levels, edges, chosen):
    high = levels.copy()
    high[chosen] += 1
    if not len(edges):
        return high
    a, b = edges.T
    for _ in range(int(high.max()) + 1):
        u, v = high[a], high[b]
        if np.max(abs(u - v)) <= 1:
            return high
        np.maximum.at(high, b, u - 1)
        np.maximum.at(high, a, v - 1)
    raise ValueError("incomplete face grading")


class Size:
    def __init__(self, mesh):
        self.star = mesh.star
        self.dim = np.array([len(k).bit_length() - 1 for k in mesh.owners])
        self.free = np.ones(len(self.dim), bool)
        for e, tags in enumerate(mesh.tags):
            for side, name in tags.items():
                if name == "base":
                    self.free[face(mesh.star[e].reshape(3, 3, 3), side)] = False

    def __call__(self, levels):
        # For open Q2, level l leaves 2**l interior coefficients per dimension.
        depth = np.full(len(self.free), levels.max(), int)
        np.minimum.at(depth, self.star.ravel(), np.repeat(levels, 27))
        return int(3 * (2 ** (depth * self.dim))[self.free].sum())


def plan(mesh, old, cap=380000):
    rank = ranking(mesh, old)
    edges = np.array([(e, f) for e, _, f, _, _ in mesh.pairs])
    cost = Size(mesh)
    for n in range(min(48, len(rank)), 0, -1):
        chosen = [e for e, a in rank[:n]]
        new = grade(old, edges, chosen)
        if cost(new) <= cap:
            return new, dict(
                eligible=rank,
                promoted=chosen,
                free=cost(new),
                increments=np.bincount(new[new > old], minlength=4).tolist(),
                max_difference=int(abs(new[edges[:, 0]] - new[edges[:, 1]]).max()),
            )
    raise ValueError("no eligible promotion in budget")


def load_levels():
    with np.load(PREVIOUS / "L2q6.npz") as state:
        return state["levels"]


def run(root, q):
    start = perf_counter()
    mesh = load()
    levels, info = plan(mesh, load_levels())
    target = root / "plan.json"
    if q == 4 and not target.exists():
        target.write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")
    assert data(target) == json.loads(json.dumps(info))
    print(
        "eligible",
        len(info["eligible"]),
        "increments",
        info["increments"],
        "budget",
        info["free"],
        flush=True,
    )
    s = Space(mesh, levels)
    assert s.nfree == info["free"] and info["max_difference"] == 1
    print("space", s.n, s.nfree, s.counts, s.spans, flush=True)
    ready = perf_counter()
    u, r = solve(s, q)
    r.update(level=3, order=q, prep_s=ready - start, elapsed_s=perf_counter() - start)
    tag = root / f"Tq{q}"
    np.savez_compressed(tag.with_suffix(".npz"), u=u, levels=levels)
    tag.with_suffix(".json").write_text(json.dumps(r, indent=2, allow_nan=False) + "\n")
    print(r, flush=True)


if __name__ == "__main__":
    if not __debug__ or sys.argv[2] not in ("4", "6"):
        raise ValueError("enable assertions; choose q4 or q6")
    run(Path(sys.argv[1]), int(sys.argv[2]))
