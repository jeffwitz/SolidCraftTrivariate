"""Regenerate and audit fitted cells. No stress input."""

import json
import sys
from pathlib import Path

import affine_space as af
import numpy as np
from run import JOB, require


def load(name):
    return json.loads(Path(name).read_text())


def boxes():
    body = json.loads(
        require(
            "feature.json",
            "ae8c9096b4f23227338fba62a585531ac37d6104c598a86970a08cb47d8be1f9",
        )
    )["body"]
    job = json.loads(require("job.json", JOB))
    pp = {p["id"]: p for p in body["parents"]}
    cells = load("auto.json")["sampled_cells"]
    for c in cells:
        af.prepare(pp[c["native_parent_id"]], c)
    return body, cells, job


def transfer(original, splices):
    import re

    links = {}
    for a, b, k in re.findall(
        r'low: "([^"]+)", high: "([^"]+)", axis: (\d+)', Path(splices).read_text()
    ):
        links[a] = a, int(k), 0
        links[b] = a, int(k), 1
    if len(links) != 20:
        raise ValueError("missing splice ancestry")
    old = {}
    for c in load(original)["sampled_cells"]:
        name = c["native_parent_id"]
        d = np.array(c["domain"], float)
        if name in links:
            name, k, side = links[name]
            d[k] = (d[k] + side) / 2
        old.setdefault(name, []).append((d, c))
    data = []
    for line in Path("cert.jsonl").read_text().splitlines():
        box = json.loads(line)
        seq = old[box["native_parent_id"]]
        (j,) = [
            i for i, (d, c) in enumerate(seq) if np.max(abs(d - box["domain"])) < 1e-13
        ]
        _, c = seq.pop(j)
        box.update(
            {
                k: c[k]
                for k in ("rails", "singular_corners", "singular_vertex")
                if k in c
            }
        )
        data.append(box)
    if (
        any(old.values())
        or len(data) != 990
        or sum(bool(c["rails"]) for c in data) != 100
    ):
        raise ValueError("invalid cover")
    Path("auto.json").write_text(json.dumps({"sampled_cells": data}))


def audit():
    body, cells, job = boxes()
    pairs = list(af.face_pairs(body, cells))
    if len(pairs) != 2190:
        raise ValueError("missing contacts")
    u = (np.polynomial.legendre.leggauss(4)[0] + 1) / 2
    t = af.grid(u, u, u)
    uv = af.grid(u, u)
    # u=(-xz,0,x²/2) about y.  Centering the polynomial avoids cancellation.
    errs = []
    gap = 0
    for c in cells:
        N, G, J = af.basis(c, t)
        if not (np.linalg.det(J) > 0).all():
            raise ValueError("nonpositive interior determinant")
        net = np.array(c["field_xyz"])
        net -= net.mean(0)

        def bend(x):
            return np.stack((-x[:, 0] * x[:, 2], x[:, 0] ** 2 / 2), axis=1)

        errs.append(np.linalg.norm(N @ bend(net) - bend(N @ net), axis=1).max())
    for first, second, orient, _ in pairs:

        def trace(f, p):
            i, k, s = f
            return af.basis(cells[i], np.insert(p, k, s, axis=1), positions_only=True)

        gap = max(
            gap,
            np.linalg.norm(
                trace(first, uv) - trace(second, af.orient(uv, orient)), axis=1
            ).max(),
        )
    if not gap < 1e-7:
        raise ValueError("open trace")
    _, joins, diag = af.reduce_space(body, cells, True, True, False, True)
    v = dict(
        cells=len(cells),
        pairs=len(pairs),
        matched=len(joins),
        gap=gap,
        max_local_bend_mm2=max(errs),
        **diag,
    )
    print(v)
    Path("extraction.json").write_text(json.dumps(v, indent=2))


if __name__ == "__main__":
    transfer(*sys.argv[1:])
    audit()
