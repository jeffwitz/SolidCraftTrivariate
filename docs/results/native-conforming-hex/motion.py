"""Transfer the reviewed planar motion to the frozen sized Hex20 mesh."""

import csv
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
from run import DEV, HERE, quality
import screen as S
import ext_motion as ext


def motion(name, p):
    q = ext.Planar(name, p)
    d = ext.improve(q)
    j, g = q.base(np.linspace(0, 1, 13))
    mapped = j + np.einsum("rqi,cid->cqdr", g, d[q.id2])
    s0, s1 = [ext.sine(a)[q.rep].min(axis=1) for a in (j, mapped)]
    return (
        q,
        d,
        [
            s0.min(),
            int(sum(s0 < 0.2)),
            s1.min(),
            int(sum(s1 < 0.2)),
            bool(np.linalg.det(mapped).min() > 0),
        ],
    )


def local_coordinates(coarse, fine, p):
    u = S.split(fine, [2] * (len(fine) - 1))
    i = np.searchsorted(coarse, u, side="right").clip(1, len(coarse) - 1) - 1
    t = [float((v - coarse[j]) / (coarse[j + 1] - coarse[j])) for v, j in zip(u, i)]
    return i, ext.lagr(p, t)[0]


def transfer(q, d, g, cells, xyz):
    blocks = []
    offset = 0
    for key in q.par:
        x, y, z = [q.m[key, k] for k in range(3)]
        nc = (len(x) - 1) * (len(y) - 1) * (len(z) - 1)
        moves = d[q.id2[offset : offset + nc]].reshape(
            len(x) - 1, len(y) - 1, len(z) - 1, q.p + 1, q.p + 1, 2
        )
        S.require(
            np.array_equal(moves, np.broadcast_to(moves[:, :, :1], moves.shape)),
            "height",
        )
        offset += nc
        i, bx = local_coordinates(x, g[key, 0], q.p)
        j, by = local_coordinates(y, g[key, 1], q.p)
        xy = np.einsum("ui,vj,uvijd->uvd", bx, by, moves[i[:, None], j[None, :], 0])
        base = (
            np.indices(tuple(len(g[key, k]) - 1 for k in range(3))).reshape(3, -1).T * 2
        )
        a = base[:, None, :] + S.order
        blocks.append(xy[a[:, :, 0], a[:, :, 1]])
    shifts = np.vstack(blocks)
    delta = np.zeros_like(xyz)
    delta[cells, :2] = shifts
    gap = np.linalg.norm(delta[cells, :2] - shifts, axis=-1).max()
    return delta, gap


def compare(name, out, cli):
    candidates = [motion(name, p) for p in (1, 2)]
    q, d, _ = max((x for x in candidates if x[2][-1]), key=lambda x: (x[2][2], x[0].p))
    g = S.grid(q.b, q.par, q.m, 6)
    xyz, cells, skin, _ = S.mesh(q.b, q.par, g)
    regions, _ = S.audit(cells, skin)
    delta, gap = transfer(q, d, g, cells, xyz)
    # Sides 3 to 6 are lateral. Check corners and midsides.
    wall = set()
    for pairs in regions.values():
        for e, f in pairs:
            if f <= 2:
                continue
            corners = set(S.faces[f - 1])
            wall.update(cells[e - 1, list(corners)])
            wall.update(
                cells[e - 1, 8 + i]
                for i, edge in enumerate(S.edges)
                if set(edge) <= corners
            )
    drift = np.linalg.norm(delta[list(wall)], axis=1).max()
    scale = np.linalg.norm(np.ptp(xyz, axis=0))
    S.require(max(gap, drift) <= scale * 1e-10, "node or wall mismatch")
    path = out / (name + ".inp")
    n = S.deck(path, xyz + delta, cells)
    r = quality(cli, path, len(cells), 20, n)
    return [
        *candidates[1][2][:2],
        *candidates[0][2][2:],
        *candidates[1][2][2:],
        q.p,
        gap / scale,
        drift / scale,
        len(cells),
        r["invalid"],
        r["undecided"],
        r["marked"],
        r["min_scaled"],
        r["max_edge_ratio"],
    ]


def main(stage, out, cli):
    S.require(stage in ("development", "reserved"), "stage")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    header = "name initial low linear low1 positive1 quadratic low2 positive2 selected gap_rel lateral_rel cells invalid undecided marked min_scaled max_edge_ratio error".split()
    writer.writerow(header)
    for line in (HERE / "SHA256SUMS").read_text().splitlines():
        sha, file = line.split()
        name = file.removesuffix(".body.json")
        if (name in DEV) != (stage == "development"):
            continue
        try:
            q, _ = ext.load(name)

            source = Path(ext.W) / "rebuilt" / file
            S.require(
                hashlib.sha256(source.read_bytes()).hexdigest() == sha
                and json.loads(source.read_text()) == q,
                "input",
            )
            writer.writerow([name, *compare(name, Path(out), cli), ""])
        except Exception as exc:
            writer.writerow([name, *([""] * (len(header) - 2)), repr(exc)])
        sys.stdout.flush()


if __name__ == "__main__":
    main(*sys.argv[1:])
