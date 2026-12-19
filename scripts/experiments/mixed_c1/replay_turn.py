"""Read-only regression on the audited retiled body and optional saved solves."""

import json
import sys
from hashlib import sha256
from pathlib import Path

import numpy as np

from turn import candidates

ROOT = Path(__file__).resolve().parents[3]


def load(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError("wrong replay revision")
    return json.loads(data)


def adjacent(body, cells, ids, t):
    from affine_space import basis, face_pairs

    pairs = list(face_pairs(body, cells))
    other = {p: q for a, b, o, _ in pairs for p, q in ((a, b), (b, a))}
    direction = np.array(t.triad[0], float)
    direction /= np.linalg.norm(direction)
    results = []
    for i, j in ids:
        for axis, end in [(1, 1), (2, 0)]:
            a = other.get((i, axis, end))
            b = other.get((j, axis, end))
            if not (a and b):
                continue
            if (a[0], b[0]) in ids:
                continue
            # The replay uses aligned axial coordinates on both surrounding
            # strips, even where the extrusion and side directions swap.
            if other.get((a[0], 0, 1)) != (b[0], 0, 0):
                raise ValueError("outside join")

            def side(face, u):
                k, f, h = face
                c = cells[k]
                if f != 1:
                    raise ValueError("outside orientation")
                pts = np.array([(u, h, s) for s in (0.125, 0.375, 0.625, 0.875)])
                N, D, J = basis(c, pts)
                v = np.array(c["u_mm"])
                v -= v[0]
                return N @ c["field_xyz"], (v.T @ D @ np.linalg.inv(J)) @ direction

            X, U = side(a, 1)
            Y, V = side(b, 0)
            np.testing.assert_allclose(X, Y, atol=1e-10, rtol=0)
            results.append((a[0], b[0], float(np.linalg.norm(U - V, axis=1).max())))
    return results


def replay(work):
    body = load(
        work / "feature.json",
        "ae8c9096b4f23227338fba62a585531ac37d6104c598a86970a08cb47d8be1f9",
    )["body"]
    gain, index, t, a = candidates(body, 16)[0]
    link = body["interfaces"][index]
    names = [link[s]["parent"] for s in ("first", "second")]
    print(
        "geometry-only choice",
        names,
        "split",
        a,
        "kappa upper",
        float(t.certificate(a)) ** 0.5,
    )
    print("end displacement", float(a) * np.linalg.norm(np.array(t.triad[0], float)))
    archive = json.loads(
        (ROOT / "docs/results/retiled-hybrid/fit/metrics.json").read_text()
    )
    for q, digest in [
        (6, "07cec4d347b2d800034ece4d9da8958ca58b76b45a9d2b9b2c0bf26626155824"),
        (8, "439a25e3fe6a29ce51d55aa481d4c63bdd4b02ae2d51f895497b24803b3aa7e9"),
    ]:
        worst = archive[str(q)]["traces"]["worst"]
        if names != worst["parents"]:
            raise ValueError("missed archived witness")
        file = work / f"matched-rail-smooth{q}.json"
        if not file.exists():
            continue
        cells = load(file, digest)["sampled_cells"]
        from affine_space import face_pairs

        ids = [
            (p[0], r[0])
            for p, r, o, _ in face_pairs(body, cells)
            if [cells[k]["native_parent_id"] for k in (p[0], r[0])] == names
        ]
        if not any(
            (i, j) == tuple(f[0] for f in worst["faces"]) for i, j in ids
        ) or any(cells[k]["rails"] for ij in ids for k in ij):
            raise ValueError("unexpected cells")
        print(q, ids, "outside tangential gradients", adjacent(body, cells, ids, t))
    return body, t, a


def mechanical(body, t, a, material):
    from test_turn import check, moved, patch

    _, _, r, b = candidates(moved(body), 16)[0]
    assert a == b and t.curve == r.curve and t.certificate(a) == r.certificate(b)
    E, nu = material["young_mpa"], material["poisson"]
    for turn in (t, r):
        check(turn, a)
        for mode, orders in [
            ("free", (10, 14, 18)),
            ("bridge", (10, 14)),
            ("compact", (20, 26)),
        ]:
            previous = None
            for n in orders:
                sol = patch(turn, a, n, E, nu, mode)
                if previous is not None:
                    np.testing.assert_allclose(sol.work, previous, atol=0, rtol=1e-8)
                print(mode, n, sol.work, sol.residual, flush=True)
                previous = sol.work


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    body, t, a = replay(folder)
    if "--solve" in sys.argv:
        job = load(
            folder / "job.json",
            "e9de39e88acfbf60987008463b3a9d47f82814e4629ec7d3d9c24bf985954f3f",
        )
        mechanical(body, t, a, job["material"])
