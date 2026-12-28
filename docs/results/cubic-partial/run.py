"""Run one experiment per Python process. See README for the two input modules."""

from pathlib import Path
import hashlib, json, resource, sys, time
import numpy as np
from scipy import sparse
from cvxopt import cholmod, matrix, spmatrix
import column_field as cf


def read(path):
    return json.loads(Path(path).read_text())


def solve(K, f):
    # Both assemblies order components in three contiguous runs.
    n = len(f) // 3
    perm = np.arange(3 * n).reshape(3, n).T.ravel()
    lower = sparse.tril(K[perm][:, perm], format="coo")
    A = spmatrix(lower.data, lower.row, lower.col, size=K.shape)
    rhs = matrix(f[perm])
    t = time.perf_counter()
    L = cholmod.symbolic(A)
    cholmod.numeric(A, L)
    dt = time.perf_counter() - t
    cholmod.solve(L, rhs)
    y = np.zeros_like(f)
    y[perm] = np.asarray(rhs).ravel()
    result = dict(
        free=len(y),
        nnz=K.nnz,
        work=float(f @ y),
        residual=float(np.linalg.norm(K @ y - f) / np.linalg.norm(f)),
        factor_s=dt,
    )
    assert result["work"] > 0 and result["residual"] < 1e-8
    return y, result


def baseline(body):
    model = cf.Model(body, 4)
    K, f = model.assemble(*cf.load_case(model.xy))
    y, out = solve(K, f)
    out.update(
        volume=model.volume, shared=model.traces.shared, gauges=model.traces.gauges
    )
    model.u = np.zeros(3 * model.ndof)
    model.u[model.used] = y
    model.u = model.u.reshape(3, -1)
    records = []

    def record(e):
        old = e.evaluate

        def log(u, v):
            records.append(
                [
                    e.cell.pid,
                    *[
                        str(cf.mix(float(a), float(b), float(t[0])))
                        for (a, b), t in zip(e.cell.box, (u, v))
                    ],
                ]
            )
            return old(u, v)

        return log

    for e in model.elems:
        e.evaluate = record(e)
    P, U, S = model.sample(200, np.random.default_rng(7))
    return out, dict(
        P=P,
        U=U,
        S=S,
        coords=np.array(records),
        bounds=np.array([model.xy[:, 0].min(), model.xy[:, 0].max()]),
    )


def reference(stem, h, q):
    import fem

    tet = fem.Tet(stem + ".step", h)
    try:
        work = tet.solve(*cf.load_case(q["bounds"][:, None]))
        U, S = tet.at(q["P"])
        assert tet.bad == 0 and np.isfinite(U).all() and np.isfinite(S).all()
        return dict(work=work, volume=tet.volume, free=tet.u.size), dict(
            P=q["P"], U=U, S=S
        )
    finally:
        tet.gmsh.finalize()


def main(stem, job):
    start = time.perf_counter()
    src = Path(stem + ".body.json")
    before = src.read_bytes()
    body = json.loads(before)
    if job == "q2":
        result, fields = baseline(body)
    else:
        with np.load(stem + "-q2.npz") as q:
            if job.startswith("tet"):
                result, fields = reference(stem, float(job[3:]), q)
            else:
                from transfer import compare

                result, fields = compare(body, int(job[-1]), q, solve)
    assert src.read_bytes() == before
    result.update(
        seconds=time.perf_counter() - start,
        peak_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
        sha256=hashlib.sha256(before).hexdigest(),
    )
    print(stem, job, result, flush=True)
    name = stem + "-" + job
    np.savez_compressed(name + ".npz", **fields)
    Path(name + ".json").write_text(json.dumps(result, indent=2))


if __name__ == "__main__":
    main(*sys.argv[1:])
