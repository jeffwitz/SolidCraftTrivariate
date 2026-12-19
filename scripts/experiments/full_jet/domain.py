"""Frozen crossing: recover axial planes from exact working-cell restrictions."""

from pathlib import Path
from sympy import QQ
from replay_star import inputs
from star_geometry import restrict
from exterior import plane, face
from native_analysis.traction_jump import face_pairs
from types import SimpleNamespace
from chart import axes
import json
import numpy as np
import affine_space as af
from physical_grid import boundary
from run import INPUT, require


def data():
    body, cells, _ = inputs(Path("."))
    job = json.loads(Path("job.json").read_text())
    pp = {p["id"]: p for p in body["parents"]}
    for i, c in enumerate(cells):
        c["index"] = i
        af.prepare(pp[c["native_parent_id"]], c)
    if len(cells) != 990 or sum(bool(c["rails"]) for c in cells) != 100:
        raise ValueError("wrong material partition")
    return body, cells, job


def surfaces(b, c, j):
    for tag in [j["supports"][0], j["loads"][0]]:
        yield [
            (row["index"], d, int(h))
            for row, d, h in boundary(b, c, tag["select"]["feature"])
        ]


def nets(b, cs):
    pp = {p["id"]: p for p in b["parents"]}
    cuts = {QQ(1, 2), QQ(1, 16)}
    for p in pp.values():
        for row in p["knots"]:
            cuts.update(QQ(*v) for v in row)
    for link in b["interfaces"]:
        for side in ("first", "second"):
            for interval in link[side]["domain"]:
                cuts.update(QQ(*v) for v in interval)
    points = {float(q): q for q in cuts}
    if len(points) != len(cuts):
        raise ValueError("ambiguous selector")
    t = SimpleNamespace(origin=(0, 0, 0), triad=np.eye(3, dtype=int).tolist())
    for c in cs:
        yield restrict(pp[c["native_parent_id"]], c, t, points)


def geometry(source):
    original = json.loads(require(source, INPUT))
    audit = json.loads(Path("audit.json").read_text())
    if (
        not audit["definition_reproduces_body"]
        or audit["body_digest"] != original["body_digest"]
    ):
        raise ValueError("history replay")
    b, cs, j = data()
    clamp, load = surfaces(b, cs, j)
    pairs = list(face_pairs(b, cs))
    assert len(pairs) == 2190
    maps = list(nets(b, cs))

    def label(a):
        f = plane(face(maps[a[0]], a))
        if f is None:
            return (-1, "0")
        return next(i for i, t in enumerate(axes) if f.diff(t)), str(
            -f.get((0, 0, 0), 0)
        )

    rows = []
    for a, d, *_ in pairs:
        if label(a) != label(d):
            raise ValueError("plane mismatch")
        rows.append((a[0], d[0], *label(a)))
    clamp = [(a[0], *label(a)) for a in clamp]
    if not clamp or not load or set((k, h) for i, k, h in clamp) != {(2, "0")}:
        raise ValueError("clamp")
    Path("planes.json").write_text(json.dumps([rows, clamp]))
    print(
        "faces",
        len(rows),
        "nonaxial",
        sum(k < 0 for i, j, k, h in rows),
        "clamp",
        len(clamp),
        "load",
        len(load),
        flush=True,
    )


if __name__ == "__main__":
    import sys

    geometry(sys.argv[1])
