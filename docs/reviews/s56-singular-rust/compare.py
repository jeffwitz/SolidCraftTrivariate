"""Cross-check full matrices, physical fields and a separately integrated cap load."""

import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse import linalg

from oracle import FEATURES, JOB, solve_fillet, write_vtu

ORDERS = (("auto", 8), ("auto", 12), ("auto", 16), ("tensor", 8), ("tensor", 12))
PROBES = np.array([[0.21, 0.32, 0.43], [0.55, 0.38, 0.76], [0.74, 0.67, 0.29]])
GRID = np.array(list(product([0.0, 0.5, 1.0], repeat=3)))
B2L = solve_fillet.tensor([2] * 3, GRID)[0]


def read(path):
    return json.loads(path.read_bytes())


def key(parent, bounds):
    return parent, tuple(tuple(map(float, ab)) for ab in bounds)


def relative(delta, reference):
    return float(np.linalg.norm(delta) / np.linalg.norm(reference))


def basis_change(cells, rust, fields):
    """Rows are Rust nodal values, columns are SciPy Bernstein coefficients."""
    lookup = {key(c.parent, c.bounds): c for c in cells}
    ndof = rust["scalar_dofs"]
    rows = {}
    external = np.zeros((ndof, 3))
    visited = set()
    for rc in rust["sampled_cells"]:
        cell = lookup[key(rc["native_parent_id"], rc["domain"])]
        if cell.id in visited:
            raise ValueError("duplicate Rust cell")
        visited.add(cell.id)
        bern = fields[cell.id].ravel()
        for rid, row, u in zip(rc["scalar_dofs"], B2L, rc["u_mm"], strict=True):
            weights = {
                int(index): float(value) for index, value in zip(bern, row) if value
            }
            if rid in rows and (
                rows[rid] != weights or not np.array_equal(external[rid], u)
            ):
                raise ValueError("inconsistent trace ownership or value")
            rows[rid] = weights
            external[rid] = u
    if visited != {c.id for c in cells} or set(rows) != set(range(ndof)):
        raise ValueError("incomplete cell or coefficient correspondence")
    triples = [(r, c, v) for r, row in rows.items() for c, v in row.items()]
    r, c, v = zip(*triples)
    change = sparse.csr_matrix((v, (r, c)), shape=(ndof, ndof))
    return change, external


def physical_stress(c, coef, E, nu):
    _, jac = solve_fillet.maps(c, PROBES)
    _, deriv = solve_fillet.tensor([2] * 3, PROBES)
    grad = coef.T @ (np.stack(deriv, axis=2) @ np.linalg.inv(jac))
    strain = (grad + grad.swapaxes(1, 2)) / 2
    mu = E / (2 * (1 + nu))
    return (
        2
        * mu
        * (
            strain
            + nu
            / (1 - 2 * nu)
            * np.trace(strain, axis1=1, axis2=2)[:, None, None]
            * np.eye(3)
        )
    )


def compare(case, scipy_dir, rust_dir, output, write_fields):
    ref, rust = read(scipy_dir / "result.json"), read(rust_dir / "result.json")
    assert ref["q"] == rust["q"]
    assert (
        ref["scalar_dofs"] == rust["scalar_dofs"]
        and ref["free_vector_dofs"] == rust["free_dofs"]
    )
    assert rust["parents"] == ref["parents"] == 5 and rust["cells"] == ref["cells"]
    job = read(scipy_dir / "job.json")
    cells = solve_fillet.make_cells(read(FEATURES[case])["body"])
    fields = np.load(scipy_dir / "fields.npz")
    change, nodal = basis_change(cells, rust, fields)
    transform = sparse.kron(change, sparse.eye(3), format="csr")
    csr = rust["stiffness"]
    blocks = np.array(csr["blocks"]).reshape(-1, 3, 3)
    K = sparse.bsr_matrix(
        (blocks, csr["columns"], csr["offsets"]), shape=(nodal.size, nodal.size)
    )
    Kbern = (transform.T @ K @ transform).tocsr()
    reference = sparse.load_npz(scipy_dir / "stiffness.npz")
    refu = fields["u_mm"].reshape(-1, 3)
    rustu = linalg.spsolve(change, nodal)
    material = job["material"]

    def stresses(u):
        return np.array(
            [
                physical_stress(
                    c,
                    u[fields[c.id].ravel()],
                    material["young_mpa"],
                    material["poisson"],
                )
                for c in cells
            ]
        )

    refstress = stresses(refu)
    expected_area = 100 - np.pi * (2.125 if case == "fillet" else 2.0) ** 2
    t = np.array(job["loads"][0]["vector_mpa"])
    area = float(np.dot(rust["applied_force_n"], t) / np.dot(t, t))
    force = np.array(rust["applied_force_n"])
    reactions = np.array(rust["reaction_force_n"])
    metrics = dict(
        stiffness=float(linalg.norm(Kbern - reference) / linalg.norm(reference)),
        displacement=relative(nodal - change @ refu, change @ refu),
        interior_stress=relative(stresses(rustu) - refstress, refstress),
        energy=abs(rust["strain_energy_n_mm"] / ref["energy_n_mm"] - 1),
        force_balance=relative(force + reactions, force),
        force=relative(force - ref["applied_force_n"], ref["applied_force_n"]),
        reactions=relative(
            reactions - fields["reaction_n"].reshape(-1, 3).sum(0), force
        ),
        loaded_area=abs(area / expected_area - 1),
        relative_residual=rust["relative_residual"],
    )
    if write_fields:
        output.mkdir(exist_ok=True, parents=True)
        for label, coeff in [("rust", rustu), ("rust-minus-scipy", rustu - refu)]:
            data = {c.id: fields[c.id] for c in cells}
            path = output / (label + ".npz")
            np.savez_compressed(path, u_mm=coeff.ravel(), **data)
            write_vtu(
                FEATURES[case],
                scipy_dir / "job.json",
                path,
                output / (label + ".vtu"),
                4,
            )
            path.unlink()
    return metrics, Kbern


def campaign(root, output):
    results = {}
    failures = []
    for case in FEATURES:
        kmats = {}
        metrics = {}
        for rule, q in ORDERS:
            rid = f"{case}-{rule}-{q}"
            directory = root / rid
            metrics[rid], kmats[rid] = compare(
                case,
                root / "oracle" / rid,
                directory,
                output / case,
                rule == "auto" and q == 16,
            )
            m = metrics[rid]
            for k, limit in dict(
                stiffness=1e-10,
                displacement=1e-7,
                interior_stress=1e-7,
                energy=1e-8,
                force_balance=1e-8,
                force=1e-8,
                reactions=1e-8,
                relative_residual=1e-8,
            ).items():
                if m[k] > limit or not np.isfinite(m[k]):
                    failures.append([rid, k, m[k], limit])
            if q >= 12 and not m["loaded_area"] <= 1e-7:
                failures.append([rid, "area", m["loaded_area"], 1e-7])
        ref = kmats[f"{case}-auto-16"]
        for rid, K in kmats.items():
            metrics[rid]["stiffness_sensitivity_vs_auto16"] = float(
                linalg.norm(K - ref) / linalg.norm(ref)
            )
        results[case] = metrics
    output.mkdir(exist_ok=True, parents=True)
    (output / "comparison.json").write_text(
        json.dumps({"cases": results, "failed": failures}, indent=2) + "\n"
    )
    if failures:
        raise ValueError(failures)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    print(json.dumps(campaign(args.runs, args.output), indent=2))
