"""Generate a test-only chain with exact compatible transverse lifts."""

import argparse
import json
from pathlib import Path
import sympy as sp

from rail_compatibility import inspect, t


def chain(body, solution, seed):
    cells = solution["sampled_cells"]
    parents = {p["id"]: p for p in body["parents"]}
    blocked = {p[j] for p in solution["c1_cell_pairs"] for j in (0, 3)}
    (rail,) = cells[seed]["rails"]
    (a, ha), (b, hb) = rail
    axis = 3 - a - b
    candidates = {}
    for i, c in enumerate(cells):
        if i in blocked or c["rails"] != [rail] or "singular_corners" in c:
            continue
        try:
            result = inspect(parents[c["native_parent_id"]], c, rail)
        except ValueError:
            continue
        p = sp.sympify(result["ratio"])
        if p.is_polynomial(t) and result["degree"] <= 3:
            candidates[i] = p
    if seed not in candidates:
        raise ValueError("unsupported seed")

    def edge(c, upper):
        return dict(
            parent=c["native_parent_id"],
            axis=axis,
            upper=upper,
            domain=[[[0, 1], [1, 1]]] * 2,
        )

    def follows(i, j):
        x, y = cells[i], cells[j]
        if candidates[i].subs(t, 1) != candidates[j].subs(t, 0):
            return False
        if any(x["domain"][d] != y["domain"][d] for d in (a, b)):
            return False
        hi, lo = x["domain"][axis][1], y["domain"][axis][0]
        if x["native_parent_id"] == y["native_parent_id"]:
            return hi == lo
        faces = [edge(x, True), edge(y, False)]
        return (
            hi == 1
            and lo == 0
            and any(
                [l["first"], l["second"]] in (faces, faces[::-1])
                and not any(l["orientation"].values())
                for l in body["interfaces"]
            )
        )

    ids = [seed]
    for reverse in [False, True]:
        while True:
            found = [
                i
                for i in candidates
                if (follows(i, ids[0]) if reverse else follows(ids[-1], i))
            ]
            if not found:
                break
            if len(found) > 1 or found[0] in ids:
                raise ValueError("branched or cyclic chain")
            ids.insert(0 if reverse else len(ids), found[0])
    if len(ids) < 3 or seed in (ids[0], ids[-1]):
        raise ValueError("need two adjacent end buffers")
    for i in ids:
        c = cells[i]
        # The correction has nonzero trace only on the b=0 inward face
        # and the joined longitudinal faces. The former must be exterior.
        if c["domain"][b][int(hb)] != int(hb) or any(
            face["parent"] == c["native_parent_id"]
            and face["axis"] == b
            and face["upper"] == hb
            for link in body["interfaces"]
            for face in (link["first"], link["second"])
        ):
            raise ValueError("shared correction face")
        yield (
            i,
            (-1 if i == ids[0] else 1 if i == ids[-1] else 0),
            *[float(candidates[i].coeff(t, k)) for k in range(4)],
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("feature", type=Path)
    cli.add_argument("result", type=Path)
    cli.add_argument("seed", type=int)
    args = cli.parse_args()
    for row in chain(
        json.loads(args.feature.read_text())["body"],
        json.loads(args.result.read_text()),
        args.seed,
    ):
        print(*row)
