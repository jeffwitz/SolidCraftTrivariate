"""Experimental trace solve on the full Rust operator. Use single-thread BLAS."""

from trace_jets import read
from trace_kernel import constraints, kernel
import json, sys
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu


def outliers(ratios, tol):
    # Isolated extreme thickness contrasts carry the largest risk of
    # amplification when an interface orientation changes abruptly.
    values = np.sort(ratios)
    if not np.all(np.isfinite(values)) or np.any(values < 1):
        raise ValueError("invalid height ratio")
    flag = np.zeros_like(values, dtype=bool)
    if len(values) < 2:
        return flag
    gaps = values[1:] / values[:-1]
    k = int(gaps.argmax())
    if gaps[k] >= 100 and values[k + 1] >= 1 / np.sqrt(tol):
        return ratios >= values[k + 1]
    return flag


def choose(data, jets, ranks, run, rank_tol):
    base = {frozenset((tuple(x[:3]), tuple(x[3:]))) for x in data.pop("base_pairs")}
    exact = np.array(
        [frozenset((tuple(x[:3]), tuple(x[3:]))) in base for x in jets["pairs"]]
    )
    if sum(exact) != len(base):
        raise ValueError("base incidence mismatch")
    if run == "base":
        accept = exact
    elif run == "full":
        accept = np.ones_like(exact)
    elif run in ("auto", "regular", "rail"):
        # A regular Q2 face has nine independent normal modes. Higher
        # ranks can remove tangential or shared physical deformation modes.
        accept = exact | (ranks <= 9)
        if run == "auto":
            ratios = jets["ratios"]
            accept |= outliers(ratios, rank_tol)
        if run == "rail":
            rails = np.array(
                [bool(c.get("rail_coefficients")) for c in data["sampled_cells"]]
            )
            accept |= rails[jets["pairs"][:, 0]] & rails[jets["pairs"][:, 3]]
    else:
        raise ValueError("unknown trial")
    return accept, exact


def solve(folder, run, rank_tol=1e-9, extension=None):
    data = read(folder)
    n = len(data["offsets"]) - 1
    jets = dict(np.load(folder / "equations.npz"))
    active = np.arange(len(jets["pairs"]))
    spectral = run == "auto"
    a, ranks = constraints(jets, n, active, rank_tol, spectral=spectral)
    print("ranks", np.unique(ranks, return_counts=True), flush=True)
    accept, exact = choose(data, jets, ranks, run, rank_tol)
    print("selected", sum(accept), "baseline", sum(exact), flush=True)
    a = a[np.repeat(accept, ranks)]
    active = active[accept]
    fixed = data["fixed"][0]
    if data["fixed"] != [fixed] * 3:
        raise ValueError("full clamp required")
    rows = data.pop("basis")
    j = np.fromiter((i for row in rows for i, _ in row), dtype=np.int32)
    v = np.fromiter((x for row in rows for _, x in row), dtype=float)
    ptr = np.cumsum([0] + [len(row) for row in rows])
    del rows
    root = sparse.csr_matrix((v, j, ptr), shape=(n, int(j.max()) + 1))
    if root[fixed].nnz and abs(root[fixed]).max() > 0:
        raise ValueError("bad clamp")
    extra = a[np.repeat(~exact[active], ranks[active])] @ root
    print("extra", extra.shape, flush=True)
    p = (
        root
        if extra.shape[0] == 0
        else root @ kernel(extra, rank_tol, spectral=spectral)
    )
    p.data[np.abs(p.data) < 1e-12] = 0
    p.eliminate_zeros()
    print("lift", p.shape, p.nnz, abs(p).max(), abs(a @ p).max(), flush=True)
    residual = []
    for i in active:
        loc = p[jets["ids"][i]]
        residual.append(
            abs(jets["hold"][i] @ loc[:, np.unique(loc.indices)].toarray()).max(
                initial=0
            )
        )
    print("hold", np.percentile(residual, [50, 90, 99, 100]), flush=True)
    if not np.all(np.isfinite(residual)) or max(residual) > 1e-6:
        raise ValueError("bad kernel")
    result, u = projected_solve(data, n, p, None if extension is None else extension[0])
    if extension is not None:
        _, data["face_extensions"], run = extension
        data["trace_trial"] = run
    u = u.astype(float).reshape(-1, 3)
    for c in data["sampled_cells"]:
        c["u_mm"] = u[c["scalar_dofs"]].tolist()
    data.update(
        result,
        verified_base_pairs=jets["pairs"][exact].tolist(),
        sampled_extra_pairs=jets["pairs"][accept & ~exact].tolist(),
        max_validation_residual=float(max(residual)),
        field_basis="experimental_numerical_trace",
    )
    (folder / (run + ".json")).write_text(json.dumps(data, allow_nan=False))


def projected_solve(data, n, p, update=None):
    if p.nnz > 200 * n:
        raise ValueError("nonlocal basis")
    force = np.array(data.pop("nodal_load_n"))
    k = sparse.bsr_matrix(
        (
            np.array(data.pop("blocks")).reshape(-1, 3, 3),
            data.pop("columns"),
            data.pop("offsets"),
        ),
        shape=(3 * n, 3 * n),
    ).tocsr()
    if update is not None:
        k = k + update
    return project_operator(k,force,p)


def project_operator(k,force,p,base=None):
    t = sparse.kron(p, sparse.eye(3), format="csr")
    f = t.T @ force
    # Form the projection by row batches so the wider intermediate
    # (K T) never has to fit in memory in its entirety.
    batch = 8192
    m = sum(
        t[i : i + batch].T @ (k[i : i + batch] @ t) for i in range(0, k.shape[0], batch)
    )
    print("solve", m.shape, m.nnz, flush=True)
    lu = splu(m.tocsc())
    # Evaluate residuals before cancellation in the near-collapsed sheets.
    k = k.astype(np.longdouble)
    t = t.astype(np.longdouble)
    del m
    y = lu.solve(f).astype(np.longdouble)
    for it in range(4):
        u = t @ y
        r = k @ u - force
        projected = t.T @ r
        if np.linalg.norm(projected) <= 1e-11 * np.linalg.norm(f) or it == 3:
            break
        y -= lu.solve(projected.astype(float))
    del lu
    result = dict(
        free_dofs=len(y),
        strain_energy_n_mm=float(u @ force / 2),
        internal_energy_n_mm=float(u @ (r + force) / 2),
        applied_force_n=force.reshape(-1, 3)[:base].sum(0).tolist(),
        relative_residual=float(np.linalg.norm(t.T @ r) / np.linalg.norm(f)),
        reaction_force_n=r.reshape(-1, 3)[:base].sum(0).astype(float).tolist(),
    )
    if not result["relative_residual"] < 1e-8 or not result["strain_energy_n_mm"] > 0:
        raise ValueError(f"unresolved system {result}")
    print(result, flush=True)
    return result, u


if __name__ == "__main__":
    solve(Path(sys.argv[1]), sys.argv[2], *map(float, sys.argv[3:]))
