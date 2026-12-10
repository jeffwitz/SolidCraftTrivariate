"""Receive the actual filleted NativeFeature using independent Q2 Bernstein fields."""

import argparse
from fractions import Fraction as F
import hashlib
from itertools import product
import json
from math import comb
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "compact_pocket"))
from iga import Parent, assemble_elasticity, quadrature, solve_dirichlet
from solve import validate_job
from topology import make_cells, topology, side_cells
from certify import jacobian_net, detect_rails, certify


def bernstein(d, x):
    return np.stack(
        [comb(d, i) * x**i * (1 - x) ** (d - i) for i in range(d + 1)], axis=1
    )


def tensor(degrees, coords):
    b = [bernstein(d, x) for d, x in zip(degrees, coords.T)]
    db = []
    for d, x in zip(degrees, coords.T):
        z = d * bernstein(d - 1, x)
        db.append(np.pad(z, ((0, 0), (1, 0))) - np.pad(z, ((0, 0), (0, 1))))

    def mul(a):
        return np.einsum("qi,qj,qk->qijk", *a).reshape(len(coords), -1)

    return mul(b), [
        mul([db[k] if k == axis else b[k] for k in range(3)]) for axis in range(3)
    ]


def maps(cell, coords):
    h = np.asarray(cell.h, dtype=float).reshape(-1, 4)
    B, dB = tensor([n - 1 for n in cell.h.shape[:3]], coords)
    H = B @ h
    xyz = H[:, :3] / H[:, 3, None]
    jac = []
    for d in dB:
        dh = d @ h
        jac.append((dh[:, :3] - xyz * dh[:, 3, None]) / H[:, 3, None])
    return xyz, np.stack(jac, axis=2)


def grid(order, dim):
    x, w = quadrature(order)
    return np.stack(np.meshgrid(*[x] * dim, indexing="ij"), axis=-1).reshape(
        -1, dim
    ), np.prod(np.meshgrid(*[w] * dim, indexing="ij"), axis=0).ravel()


def rules(rails, order):
    pts, weights = grid(order, 3)
    if not rails:
        yield pts, weights
        return
    axes = [a for a, _ in rails[0]]
    if any([a for a, _ in rail] != axes for rail in rails):
        raise ValueError("unsupported intersecting rail directions")
    halves = [1 if len({dict(rail)[a] for rail in rails}) == 1 else 0.5 for a in axes]
    r, t = pts[:, 0], pts[:, 1]
    if len(rails) != 1 / (halves[0] * halves[1]):
        raise ValueError("unsupported singular rail arrangement")
    for rail in rails:
        for first, second in [(r, r * t), (r * t, r)]:
            out = np.empty_like(pts)
            for (axis, side), scale, param in zip(rail, halves, (first, second)):
                out[:, axis] = side + (1 - 2 * side) * scale * param
            out[:, 3 - sum(axes)] = pts[:, 2]
            yield out, weights * r * np.prod(halves)


def run(feature, jobfile, order, rule, dest):
    feature_bytes = feature.read_bytes()
    body = json.loads(feature_bytes)["body"]
    job = json.loads(jobfile.read_bytes())
    validate_job(job)
    if order < 2:
        raise ValueError("quadrature needs at least two points")
    cells = make_cells(body)
    if len(cells) > job["plan"]["max_cells"]:
        raise ValueError("mechanical cell budget exceeded")
    ids, checks = topology(body, cells)
    by_id = {c.id: c for c in cells}
    rails = {}
    audit = {}
    for c in cells:
        net = jacobian_net(c.h)
        rail = detect_rails(net)
        depth = certify(net, rail)
        rails[c.id] = rail
        audit[c.id] = dict(bernstein_shape=net.shape, rails=rail, bisections=depth)
    # The common assembler visits one normalized temporary Bezier cell at a time.
    knots = [F(0)] * 3 + [F(1)] * 3
    field = {
        c.id: Parent(c.id, (2, 2, 2), (knots, knots, knots), (3, 3, 3), None)
        for c in cells
    }

    def volume(p, axes, unused, q):
        c = by_id[p.id]
        for x, w in rules(rails[c.id] if rule == "duffy" else (), q):
            xyz, J = maps(c, x)
            det = np.linalg.det(J)
            if np.any(det <= 0):
                raise ValueError("nonpositive interior Jacobian")
            N, dN = tensor([2] * 3, x)
            yield dict(
                active=np.arange(27),
                R=N,
                X=xyz,
                grad=np.stack(dN, axis=2) @ np.linalg.inv(J),
                det=det,
                weights=w,
            )

    fixed = set()
    loaded = []
    loaded_area = 0.0
    for entry, clamp in [(job["supports"][0], True), (job["loads"][0], False)]:
        select = entry["select"]
        plane = select["plane"]
        seen = False
        for record in body["boundary_regions"]:
            if record["feature"] != select["feature"]:
                continue
            reg = record["region"]
            for c in side_cells(cells, reg).values():
                axis, sign = reg["axis"], int(reg["upper"])
                face = np.take(c.h, -1 if sign else 0, axis=axis)
                if not np.all(
                    face[..., plane["axis"]] == F(plane["coordinate_mm"]) * face[..., 3]
                ):
                    continue
                seen = True
                if clamp:
                    fixed.update(
                        3 * i + d
                        for i in np.take(ids[c.id], -1 if sign else 0, axis).flat
                        for d in entry["components"]
                    )
                else:
                    loaded.append(
                        {
                            "region": dict(
                                parent=c.id,
                                axis=axis,
                                upper=bool(sign),
                                domain=[[[0, 1], [1, 1]]] * 2,
                            )
                        }
                    )
        if not seen:
            raise ValueError("empty mechanical face selection")

    def surface(p, reg, q, sign):
        nonlocal loaded_area
        xy, w = grid(q, 2)
        axis = reg["axis"]
        tan = [i for i in range(3) if i != axis]
        coords = np.empty((len(w), 3))
        coords[:, axis] = int(reg["upper"])
        coords[:, tan] = xy
        xyz, J = maps(by_id[p.id], coords)
        dA = (
            np.cross(J[:, :, tan[0]], J[:, :, tan[1]])
            * ((-1) ** axis)
            * (1 if reg["upper"] else -1)
        )
        loaded_area += np.linalg.norm(dA, axis=1) @ w
        N, _ = tensor([2] * 3, coords)
        yield np.arange(27), N, xyz, dA, w

    K, f, _, _ = assemble_elasticity(
        {"boundary_regions": loaded},
        field,
        ids,
        order,
        job["material"]["young_mpa"],
        job["material"]["poisson"],
        volume_rule=volume,
        surface_rule=surface,
        boundary_traction=lambda r, x, a: (
            np.linalg.norm(a, axis=1)[:, None] * job["loads"][0]["vector_mpa"]
        ),
    )
    fixed = sorted(fixed)
    u, res, react, free = solve_dirichlet(K, f, fixed, np.zeros(len(fixed)))
    external = f.reshape(-1, 3).sum(0)
    imb = np.linalg.norm(external + react.reshape(-1, 3).sum(0)) / np.linalg.norm(
        external
    )
    dest.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(dest / "fields.npz", u_mm=u, force_n=f, reaction_n=react, **ids)
    result = dict(
        feature_sha256=hashlib.sha256(feature_bytes).hexdigest(),
        job_sha256=hashlib.sha256(jobfile.read_bytes()).hexdigest(),
        parents=len(body["parents"]),
        cells=len(cells),
        external_interface_pairs=checks,
        intra_parent_pairs=sum(
            c.parent == d.parent
            and any(
                c.bounds[a][1] == d.bounds[a][0]
                and all(c.bounds[t] == d.bounds[t] for t in range(3) if t != a)
                for a in range(3)
            )
            for c in cells
            for d in cells
        ),
        scalar_dofs=len(u) // 3,
        free_vector_dofs=len(free),
        q=order,
        rule=rule,
        loaded_area_mm2=loaded_area,
        applied_force_n=external.tolist(),
        report=audit,
        energy_n_mm=float(u @ f / 2),
        compliance_n_mm=float(u @ f),
        relative_residual=res,
        relative_force_imbalance=float(imb),
    )
    (dest / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    print(rule, order, len(free), loaded_area, u @ f / 2, res, imb, flush=True)
    if not (res < 1e-8 and imb < 1e-8):
        raise ValueError("failed mechanical residual or force balance")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("feature", "job", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--order", type=int, required=True)
    parser.add_argument("--rule", choices=["duffy", "tensor"], default="duffy")
    a = parser.parse_args()
    run(a.feature, a.job, a.order, a.rule, a.output)
