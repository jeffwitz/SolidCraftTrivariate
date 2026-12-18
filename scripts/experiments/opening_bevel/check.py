"""One-sided native contacts and common physical probes. No smoothing."""

from pathlib import Path
import json
import sys
import numpy as np
from run import ROOT, STATIONS, require, inputs, mech
from affine_space import prepare, grid, basis, face_pairs, orient, evaluate_field
from native_analysis.sample_nodal_fields import evaluate

sys.path.insert(0, str(ROOT / "scripts/experiments/wall_fem"))
from control import leaf_check
from compare import score, vm, diff


def fem_field(tag, points):
    import fem

    mesh, _, g = fem.system(tag)
    g.vec.FV().NumPy()[:] = np.load(tag + ".npy")
    mp = mesh(*points.T)
    if np.any(mp["nr"] < 0):
        raise ValueError("missing FEM point")
    n = fem.n
    residual = n.CF((n.x, n.y, n.z))(mp) - points
    if not np.linalg.norm(residual, axis=1).max() < 1e-6:
        raise ValueError("inaccurate FEM inverse")
    return fem.stress(g, True)(mp).reshape(-1, 3, 3)


def contacts(body, cells, field, mat):
    uv = grid(*[(np.polynomial.legendre.leggauss(4)[0] + 1) / 2] * 2)
    rows = []
    worst = None
    for first, second, o, separate in face_pairs(body, cells):
        data = []
        for (i, k, s), points in [(first, uv), (second, orient(uv, o))]:
            x, u, sigma, j = field(cells[i], np.insert(points, k, s, axis=1), mat)
            n = np.cross(j[:, :, (k + 1) % 3], j[:, :, (k + 2) % 3]) * (2 * s - 1)
            n /= np.linalg.norm(n, axis=1)[:, None]
            data.append((x, u, sigma, n))
        (x, u, s, n), (y, v, t, m) = data
        if not ((n * m).sum(1) < 0).all():
            raise ValueError("invalid normals")
        traction = np.einsum("ijk,ik->ij", s - t, n)
        rows.append(
            [
                np.linalg.norm(d.reshape(len(uv), -1), axis=1).max()
                for d in (x - y, u - v, s - t, traction)
            ]
        )
        if worst is None or rows[-1][2] > worst["tensor"]:
            index = np.linalg.norm(s - t, axis=(1, 2)).argmax()
            worst = dict(
                tensor=rows[-1][2],
                xyz=x[index].tolist(),
                parents=[cells[i]["native_parent_id"] for i, k, z in (first, second)],
                faces=[first, second],
            )
    maxima = np.max(rows, axis=0)
    return dict(
        count=len(rows),
        worst=worst,
        max_xyz_mm=maxima[0],
        max_u_mm=maxima[1],
        tensor=maxima[2],
        traction=maxima[3],
        passed=bool(np.all(maxima <= [1e-7, 1e-7, 1e-5, 1e-5])),
    )


def fitted(body, cells, points, mat):
    parents = {p["id"]: p for p in body["parents"]}

    def sample(c, t, material):
        if "field_degrees" in c:
            return evaluate_field(c, t, material, stresses=True, trace=True)
        return evaluate(
            parents[c["native_parent_id"]],
            c,
            t,
            material,
            stresses=True,
            point_cloud=True,
            trace=True,
        )

    return probe_cells(parents, cells, points, mat, sample), sample


def probe_cells(parents, cells, points, mat, sample):
    """Use the same guarded inversion with a supplied per-cell evaluator."""
    stress = np.full((len(points), 3, 3), np.nan)
    # Broad phase: the parent hull bounds all its positive-weight restrictions.
    for c in cells:
        p = parents[c["native_parent_id"]]
        net = np.asarray(p["controls"], float)
        xyz = net[:, :3] / net[:, 3:]
        ids = np.flatnonzero(
            np.isnan(stress[:, 0, 0])
            & np.all((points >= xyz.min(0)) & (points <= xyz.max(0)), 1)
        )
        if not len(ids):
            continue
        geom = dict(domain=c["domain"])
        prepare(p, geom)
        t = np.full((len(ids), 3), 0.5)
        for _ in range(24):
            v, _, jac = basis(geom, t)
            delta = points[ids] - v @ geom["field_xyz"]
            ok = np.linalg.norm(delta, axis=1) < 1e-9
            if np.any(ok):
                x, _, s, _ = sample(c, t[ok], mat)
                if not np.linalg.norm(points[ids[ok]] - x, axis=1).max() <= 1e-7:
                    raise ValueError("inaccurate fitted inverse")
                stress[ids[ok]] = s
            if ok.all():
                break
            step = np.linalg.solve(jac[~ok], delta[~ok, :, None])[..., 0]
            next_t = np.clip(t[~ok] + step, 0, 1)
            moving = np.max(abs(next_t - t[~ok]), 1) > 1e-13
            ids, t = ids[~ok][moving], next_t[moving]
            if not len(ids):
                break
    if not np.isfinite(stress).all():
        raise ValueError(f"{np.isnan(stress[:, 0, 0]).sum()} missing fitted points")
    return stress


def sensitivity(lo, hi, e1, e2):
    changes = [diff(vm(lo[a, b]), vm(hi[a, b])) for a, b in np.ndindex(2, 2)]
    energy = abs(e1 / e2 - 1)
    return dict(
        energy=energy,
        profiles=changes,
        passed=bool(energy < 0.002 and max(changes) < 0.02),
    )


def assess(tag, sol, ref, xyz, values, truth, traces, leaves):
    rows = [score(xyz[i, j], values[i, j], truth[i, j], j) for i, j in np.ndindex(2, 2)]
    res = sol["relative_residual"]
    load = np.asarray(sol["applied_force_n"])
    balance = np.linalg.norm(load + sol["reaction_force_n"]) / np.linalg.norm(load)
    energy = sol["strain_energy_n_mm"]
    volume, area = sol["volume_mm3"], sol["area_mm2"]
    base = (
        abs(volume / ref["volume"] - 1) <= 0.001
        and abs(area / ref["area"] - 1) <= 0.001
        and abs(energy / ref["energy"] - 1) <= 0.01
        and max(res, balance) < 1e-8
    )
    return dict(
        tag=tag,
        dofs=sol["free_dofs"],
        volume=volume,
        area=area,
        energy=energy,
        energy_error=abs(energy / ref["energy"] - 1),
        imbalance=balance,
        residual=res,
        profiles=rows,
        traces=traces,
        leaves=leaves,
        base_pass=bool(base),
        profile_pass=all(r["passed"] for r in rows),
        jump_pass=traces["passed"]
        and all(max(x["tensor"], x["traction"]) <= 1e-5 for x in leaves),
    )


def main():
    body, job = inputs()
    mat = job["material"]
    require("probes.npz", STATIONS)
    xyz = np.load("probes.npz")["xyz"]
    points = xyz.reshape(-1, 3)
    fields = {}
    diagnostics = {}
    rational = ["matched-rail-smooth6", "matched-rail-smooth8"]
    for tag in ["fitted", "q6", "q8", *rational]:
        sol = json.loads(Path(tag + ".json").read_text())
        if tag == "fitted" or tag in rational:
            cells = sol["sampled_cells"]
            if tag in rational:
                base = diagnostics["fitted"][0]

                def partition(q):
                    return [
                        (c["native_parent_id"], c["domain"]) for c in q["sampled_cells"]
                    ]

                if partition(base) != partition(sol):
                    raise ValueError("geometry partition changed")
                sol["volume_mm3"] = base["integrated_volume_mm3"]
            else:
                sol["volume_mm3"] = sol["integrated_volume_mm3"]
            sol["area_mm2"] = -sol["applied_force_n"][2]
            s, sample = fitted(body, cells, points, mat)
            leaves = []
        else:
            cells, _ = mech.pg.prepare_grid(
                body,
                json.loads(Path("cells.json").read_text()),
                job,
                21,
                sol["order"],
                0.001,
            )
            s = mech.evaluator(sol)(points, mat)[1]
            sample = mech.pg.sampler(sol)
            leaves = leaf_check(sol)
        traces = contacts(body, cells, sample, mat)
        print(tag, traces, flush=True)
        fields[tag] = s.reshape(*xyz.shape, 3)
        diagnostics[tag] = sol, traces, leaves
    for tag in ["P4", "P5"]:
        fields[tag] = fem_field(tag, points).reshape(*xyz.shape, 3)
    refs = [json.loads(Path(t + ".json").read_text()) for t in ("P4", "P5")]
    result = dict(
        fem=refs,
        rational_order_change=sensitivity(
            fields[rational[0]],
            fields[rational[1]],
            *[diagnostics[t][0]["strain_energy_n_mm"] for t in rational],
        ),
        reference_change=sensitivity(
            fields["P4"], fields["P5"], *[t["energy"] for t in refs]
        ),
        order_change=sensitivity(
            fields["q6"],
            fields["q8"],
            *[diagnostics[t][0]["strain_energy_n_mm"] for t in ("q6", "q8")],
        ),
    )
    for tag, (sol, traces, leaves) in diagnostics.items():
        result[tag] = assess(
            tag, sol, refs[-1], xyz, fields[tag], fields["P5"], traces, leaves
        )
        result[tag]["basis"] = sol["field_basis"]
        if tag in rational:
            result[tag]["reduction"] = sol["diagnostic"]
    result["reference_profiles"] = [
        score(xyz[i, j], fields["P4"][i, j], fields["P5"][i, j], j)
        for i, j in np.ndindex(2, 2)
    ]
    Path("metrics.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    np.savez_compressed("stresses.npz", xyz=xyz, **fields)


if __name__ == "__main__":
    main()
