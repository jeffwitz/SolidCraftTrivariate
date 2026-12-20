"""Frozen H0 cost and connected-sheet propagation diagnostic."""

from pathlib import Path
import sys
import json
import numpy as np
from scipy.spatial.distance import pdist
from scipy.sparse.csgraph import connected_components, shortest_path
from scipy.sparse import coo_matrix
from assign import directions, mismatch, cost, solve
from prepare import ROOT


def propagation(plan, baseline, links, bad, data):
    p = np.asarray(data["centres"])
    increased = {
        3 * i + j
        for i, n in plan.items()
        for j, v in enumerate(n)
        if v > baseline[i][j]
    }
    edges = []
    for f, link in links.items():
        if f in bad:
            continue
        q = data["faces"][f]
        for i, k, j, y in directions(link):
            edges.append(
                (
                    3 * i + k,
                    3 * j + y,
                    np.linalg.norm(p[i] - q) + np.linalg.norm(p[j] - q),
                )
            )
    m = 3 * len(p)
    graph = coo_matrix(
        ([e[2] for e in edges], ([e[0] for e in edges], [e[1] for e in edges])),
        shape=(m, m),
    ).tocsr()
    _, comp = connected_components(graph, directed=False)
    sheets = []
    for g in sorted({comp[i] for i in increased}):
        ids = np.flatnonzero(comp == g)
        sub = graph[ids][:, ids]
        span = float(pdist(p[ids // 3]).max(initial=0))
        sheets.append(
            dict(
                axes=ids.tolist(),
                length=len(ids),
                hops=int(shortest_path(sub, directed=False, unweighted=True).max()),
                mm=float(shortest_path(sub, directed=False).max()),
                span=span,
                relative=span / data["diag"],
            )
        )
    return sheets


def measure(plan, base, links, data):
    old = mismatch(base, links)
    bad = mismatch(plan, links)
    sheets = propagation(plan, base, links, bad, data)
    change = np.array([np.array(n) - base[i] for i, n in plan.items()])
    stats = dict(
        children=cost(plan),
        remaining=len(bad),
        fixed=len(old - bad),
        new=len(bad - old),
        changed=int((change != 0).any(1).sum()),
        up=int((change > 0).sum()),
        down=int((change < 0).sum()),
        sheets=len(sheets),
    )
    for key in ("length", "hops", "mm", "span", "relative"):
        stats[key] = max((s[key] for s in sheets), default=0)
    return dict(metrics=stats, conflicts=sorted(bad), plan=plan, sheets=sheets)


def run(name, mode="columns", task=None):
    if mode == "threshold":
        from threshold import solve as optimize
    else:
        optimize = solve
    d = json.loads(Path(name + "-menus.json").read_text())
    menus = {i: options for i, options in enumerate(d["plans"]) if options}
    all_links = list(
        map(json.loads, (ROOT / name / "links.jsonl").read_text().splitlines())
    )
    links = {
        i: z for i, z in enumerate(all_links) if z[0][0] in menus and z[1][0] in menus
    }
    base = {i: n[0] for i, n in menus.items()}
    status = list(
        map(json.loads, (ROOT / name / "status.jsonl").read_text().splitlines())
    )
    if mismatch(base, links) != {i for i, s in enumerate(status) if s == "conflict"}:
        raise ValueError("baseline")
    out = dict(
        eligible=len(menus),
        faces=len(links),
        diag=d["diag"],
        excluded=sorted(set(range(len(all_links))) - links.keys()),
        base=measure(base, base, links, d),
    )
    print(name, out["base"]["metrics"], flush=True)
    for tag, budget in [
        ("free", None),
        ("125", cost(base) * 5 // 4),
        ("200", cost(base) * 2),
    ]:
        if task and task != tag:
            continue
        plan, solver = optimize(menus, links, budget)
        if plan is None:
            raise ValueError(solver)
        r = measure(plan, base, links, d)
        out[tag] = dict(**r, solver=solver, budget=budget)
        print(name, tag, r["metrics"], solver, flush=True)
        Path(name + ("-" + task if task else "") + "-h0.json").write_text(
            json.dumps(out, allow_nan=False) + "\n"
        )


if __name__ == "__main__":
    run(*sys.argv[1:])
