"""Transfer only the immersed pilot's geometric selection to native wall pairs."""

import json
from pathlib import Path
import sys
import numpy as np
import physical_thb as mech
from domain import data, nets, af
from chart import axes
from run import INPUT, require


def marker(source, job):
    body = json.loads(require(source / "feature.json", INPUT))["body"]
    cells = json.loads(
        require(
            source / "cells.json",
            "8a33aba8dc9966e9791c66182d183de2166df0fccf3bb3935aa592e519ff96c4",
        )
    )
    cells, frame = mech.pg.prepare_grid(body, cells, job, 21, 8, 0.001)
    marks = mech.sweep_markers(body, cells, job, frame)
    masks = mech.regions(frame, marks, 5)
    print("pilot", frame, "marked", [int(a.sum() // 4) for a in masks[1:]], flush=True)
    if len(masks) != 6:
        raise ValueError("incomplete pilot")
    return frame, masks


def pairs(body, cells, frame):
    # Admit regular extrusions of a common transverse section. The axial
    # coordinate can have a variable length, but is affine across each layer.
    maps = list(nets(body, cells))
    direction = int(np.argmax(abs(frame["axes"][:, 0])))
    if direction != 1:
        raise ValueError("this benchmark lift uses the Y sweep")
    edges = list(af.face_pairs(body, cells))
    used = {p for a, b, *_ in edges for p in (a, b)}
    fixed = {
        p
        for tag in ("start", "end")
        for c, k, s in af.boundary(body, cells, tag)
        for p in [(c["index"], k, s)]
    }
    u, v, w = axes
    for a, b, o, _ in edges:
        i, j = a[0], b[0]
        if (
            a[1:] != (2, 1)
            or b[1:] != (2, 0)
            or any(o.values())
            or cells[i]["rails"]
            or cells[j]["rails"]
        ):
            continue
        sides = [
            s for s in (0, 1) if all((t, 1, s) not in used | fixed for t in (i, j))
        ]
        if len(sides) != 1:
            continue
        p, q = maps[i], maps[j]
        if p[-1] != 1 or q[-1] != 1:
            continue
        if any(
            f != g or f.diff(w)
            for k, (f, g) in enumerate(zip(p[:3], q[:3]))
            if k != direction
        ):
            continue
        y, z = p[direction], q[direction]
        if y.diff(w).diff(w) or z.diff(w).diff(w) or y.compose(w, 1) != z.compose(w, 0):
            continue
        if not y.compose(w, 1).is_ground:
            continue
        yield i, j, sides[0]


def projected(c, frame, masks, n):
    area = np.ones((n, n), bool)
    out = []
    for lev, mask in enumerate(masks[1:]):
        line = (np.arange(n) + 0.5) / n
        x = af.basis(c, af.grid(line, line, np.array([1.0])), positions_only=True)
        loc = ((x - frame["origin"]) @ frame["axes"])[:, 1:]
        ij = np.floor(loc / frame["h"][1:] * 2**lev).astype(int)
        if np.any(ij < 0) or np.any(ij >= np.array(mask.shape) // 2):
            raise ValueError("outside pilot")
        area = area & mask[::2, ::2][tuple(ij.T)].reshape(n, n)
        out.append(area.copy())
        area = area.repeat(2, 0).repeat(2, 1)
        n *= 2
    return out


def generate(source, n):
    b, cs, j = data()
    frame, masks = marker(source, j)
    rows = list(pairs(b, cs, frame))
    print("matched", len(rows), flush=True)
    records = []
    for i, k, s in rows:
        cover = projected(cs[i], frame, masks, n)
        if cover[0].any():
            records.append([i, k, s, [np.flatnonzero(c).tolist() for c in cover]])
    print(
        "selected",
        len(records),
        "panels",
        np.sum([[len(z) for z in r[-1]] for r in records], axis=0),
    )
    Path("mark.json").write_text(json.dumps(dict(n=n, pairs=records)))


if __name__ == "__main__":
    generate(Path(sys.argv[1]), int(sys.argv[2]))
