"""Job-local LP64 Cholesky factors. No third-party solver is bundled."""

import ctypes as ct
import os
from pathlib import Path
import sys
import numpy as np


def library():
    """Only search the active installation, a user-configured prefix or the loader."""
    name = "libmkl_rt.so.3"
    directories = [Path(sys.prefix) / "lib"]
    if os.environ.get("MKLROOT"):
        root = Path(os.environ["MKLROOT"])
        directories[:0] = [root / "lib", root / "lib/intel64"]
    directories.append(Path.home() / ".local/share/solidcraft-trivariate/mkl")
    for folder in directories:
        path = folder / name
        if path.is_file() and path.is_absolute():
            return str(path.resolve())
    return name


def arg(i):
    return ct.byref(ct.c_int(i))


def ptr(v):
    return ct.c_void_p(v.ctypes.data)


def validate(matrix):
    matrix.check_format(full_check=True)
    n = matrix.shape[0]
    if (
        matrix.format != "csr"
        or matrix.shape != (n, n)
        or not n
        or matrix.indices.dtype != np.int32
        or matrix.indptr.dtype != np.int32
        or not matrix.has_canonical_format
        or matrix.data.dtype != np.float64
        or any(
            not v.flags.c_contiguous
            for v in (matrix.data, matrix.indices, matrix.indptr)
        )
        or not np.isfinite(matrix.data).all()
        or np.any(np.diff(matrix.indptr) <= 0)
        or not np.array_equal(matrix.indices[matrix.indptr[:-1]], np.arange(n))
        or np.any(matrix.diagonal() <= 0)
    ):
        raise ValueError("PARDISO needs LP64 upper CSR with positive diagonal")


class Cholesky:
    """Hold only one factorization. Release the handle even on solver errors."""

    def __init__(self):
        if os.environ.get("MKL_INTERFACE_LAYER", "LP64").upper() != "LP64":
            raise ValueError("PARDISO needs LP64")
        self.lib = ct.CDLL(library())
        self.pt = (ct.c_void_p * 64)()
        self.ip = (ct.c_int * 64)()
        self.lib.pardisoinit(self.pt, arg(2), self.ip)
        self.ip[1], self.ip[7], self.ip[26], self.ip[34] = 2, 4, 1, 1
        self.matrix = None

    def _call(self, phase, rhs=None):
        mat = self.matrix
        n = mat.shape[0]
        if rhs is None:
            rhs = np.zeros(n)
        x = np.empty_like(rhs)
        err = ct.c_int()
        self.lib.pardiso(
            self.pt,
            arg(1),
            arg(1),
            arg(2),
            arg(phase),
            arg(n),
            ptr(mat.data),
            ptr(mat.indptr),
            ptr(mat.indices),
            arg(0),
            arg(1),
            self.ip,
            arg(0),
            ptr(rhs),
            ptr(x),
            ct.byref(err),
        )
        if err.value:
            raise RuntimeError(f"PARDISO {phase} code {err.value}")
        if phase == 22 and self.ip[13]:
            raise ValueError("PARDISO perturbed a pivot in an SPD solve")
        return x

    def factorize(self, matrix):
        validate(matrix)
        if self.matrix is None:
            self.matrix = matrix
            self._call(11)
        else:
            if not same_graph(self.matrix, matrix):
                raise ValueError("PARDISO symbolic graph changed")
            self.matrix = matrix
        self._call(22)

    def solve(self, rhs, *, refine=True):
        if (
            rhs.shape != (self.matrix.shape[0],)
            or rhs.dtype != np.float64
            or not rhs.flags.c_contiguous
            or not np.isfinite(rhs).all()
        ):
            raise ValueError("PARDISO needs a finite contiguous double RHS")
        self.ip[7] = 4 if refine else 0
        return self._call(33, rhs.copy())

    def close(self):
        if self.matrix is not None:
            try:
                self._call(-1)
            finally:
                self.matrix = None


def same_graph(a, b):
    return (
        a.shape == b.shape
        and np.array_equal(a.indptr, b.indptr)
        and np.array_equal(a.indices, b.indices)
    )


def factor(matrix, b, x):
    """Compatibility entry point for the independent FEM comparison."""
    if (
        b.shape != x.shape
        or b.ndim != 1
        or x.dtype != np.float64
        or not x.flags.writeable
        or not x.flags.c_contiguous
    ):
        raise ValueError("PARDISO needs contiguous double vectors")
    solver = Cholesky()
    try:
        solver.factorize(matrix)
        x[:] = solver.solve(b)
    finally:
        solver.close()


def portable_factor(A):
    from scipy.sparse.linalg import splu

    lu = splu(
        A.tocsc(),
        permc_spec="MMD_AT_PLUS_A",
        diag_pivot_thresh=0,
        options=dict(SymmetricMode=True),
    )
    if not np.array_equal(lu.perm_r, lu.perm_c) or not np.all(lu.U.diagonal() > 0):
        raise ValueError("unresolved or indefinite displacement system")
    return lu


def portable(A, b):
    return portable_factor(A).solve(b)


class PortablePilot:
    def __init__(self, A):
        self.lu = portable_factor(A)

    def solve(self, rhs, *, refine=False):
        return self.lu.solve(rhs)

    def close(self):
        self.lu = None


def corrected(A, b, pilot, first, limit=20):
    """Experimental fixed preconditioner. Always use the actual operator."""
    from scipy.sparse.linalg import LinearOperator, cg

    steps = 0

    def precondition(r):
        nonlocal steps
        steps += 1
        z = pilot.solve(r, refine=False)
        if not (z @ r > 0):
            raise ValueError("nonpositive pilot correction")
        return z

    def apply(v):
        w = A @ v
        if np.any(v) and not v @ w > 0:
            raise ValueError("nonpositive PCG curvature")
        return w

    M = LinearOperator(A.shape, matvec=precondition, dtype=float)
    op = LinearOperator(A.shape, matvec=apply, dtype=float)
    x, status = cg(op, b, x0=first, M=M, rtol=1e-12, atol=0, maxiter=limit)
    residual = np.linalg.norm(A @ x - b) / np.linalg.norm(b)
    if status or not residual < 1e-8:
        raise ValueError(f"pilot PCG failed to resolve final operator ({steps}, {residual})")
    print("pilot PCG applications", steps, flush=True)
    return x


class Session:
    """One linear solve or a single adaptive run, never shared across jobs."""

    def __init__(self):
        self.mode = os.environ.get("SCT_THB_DIRECT", "scipy")
        self.reuse = os.environ.get("SCT_THB_REUSE", "symbolic")
        if self.mode not in ("scipy", "mkl"):
            raise ValueError("THB solver must be scipy or mkl")
        if self.reuse not in ("off", "symbolic", "pcg", "matrix-free", "two-level"):
            raise ValueError("SCT_THB_REUSE must be off, symbolic, pcg, matrix-free or two-level")
        if self.reuse == "pcg" and self.mode != "mkl":
            raise ValueError("pilot PCG requires PARDISO")
        self.solver = self.space = self.ext = self.first = None

    def __enter__(self):
        return self

    def close(self):
        if self.solver is not None:
            self.solver.close()
        self.solver = self.space = self.ext = self.first = None

    def __exit__(self, *_):
        self.close()

    def preparing(self, space):
        # Never retain old factors while assembling a new accepted hierarchy.
        if self.space is not space:
            self.close()

    def can_apply(self, space, extension):
        if self.reuse not in ("matrix-free", "two-level") or self.first is None or self.space is not space:
            return False
        ext = extension.tocsr(copy=True)
        ext.sum_duplicates()
        if same_graph(ext, self.ext) and np.array_equal(ext.data, self.ext.data):
            return True
        if ext.shape != self.ext.shape:
            return False
        # constraints() stores each free coefficient as an identity row.
        # Only allow an empty row to switch to/from a weak multi-point
        # extension. All singletons (including clamp partners) and all
        # common extension rows must match exactly. No old extension is
        # applied to the new operator, right-hand side or reactions.
        previous, current = np.diff(self.ext.indptr), np.diff(ext.indptr)
        switched = (previous == 0) ^ (current == 0)
        if not switched.any() or np.any((previous + current)[switched] <= 1):
            return False
        if (self.ext[~switched] - ext[~switched]).nnz:
            return False
        print("THB reprojected weak rows", int(switched.sum()), flush=True)
        return True

    def solve(self, A, b, space=None, extension=None):
        from scipy import sparse

        if self.mode == "scipy":
            if self.reuse != "matrix-free" or space is None or extension is None:
                return portable(A, b)
            self.close()
            self.solver = PortablePilot(A)
            self.space, self.ext = space, extension.tocsr(copy=True)
            self.ext.sum_duplicates()
            self.first = self.solver.solve(b)
            return self.first.copy()
        upper = sparse.triu(A, format="csr")
        upper.sum_duplicates()
        # The adaptive loop retains the very same immutable hierarchy on
        # an order change. A new marking always creates another list.
        remember = space is not None and extension is not None and self.reuse != "off"
        ext = extension.tocsr(copy=True) if remember else None
        if remember:
            ext.sum_duplicates()
        repeated = (
            remember
            and self.space is space
            and same_graph(ext, self.ext)
            and np.array_equal(ext.data, self.ext.data)
            and same_graph(upper, self.solver.matrix)
        )
        if not repeated:
            self.close()
            self.solver = Cholesky()
            self.space, self.ext = (space, ext) if remember else (None, None)
        elif np.array_equal(upper.data, self.solver.matrix.data):
            print("reusing unchanged Cholesky factor", flush=True)
            return self.solver.solve(b)
        elif self.reuse == "pcg":
            validate(upper)
            return corrected(A, b, self.solver, self.first)
        else:
            print("reusing symbolic analysis, refactoring", flush=True)
        self.solver.factorize(upper)
        x = self.solver.solve(b)
        if remember and self.reuse in ("pcg", "matrix-free"):
            self.first = x.copy()
        if not remember:
            self.close()
        return x


if __name__ == "__main__":
    # Run in a disposable process before the actual solver loads NumPy.
    from scipy.sparse import csr_matrix

    A = csr_matrix([[2.0, -1.0], [0.0, 2.0]])
    x = np.empty(2)
    factor(A, np.array([0.0, 3.0]), x)
    if not np.allclose(x, [1.0, 2.0], atol=0, rtol=32 * np.finfo(float).eps):
        raise RuntimeError("PARDISO startup test failed")
    print("SCT-LP64-OK")
