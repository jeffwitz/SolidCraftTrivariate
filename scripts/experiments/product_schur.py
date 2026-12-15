"""Energy orthogonalization for a small dense border of a mixed system."""

import numpy as np
from scipy.sparse.linalg import splu


class Schur:
    def __init__(self, system, ndisplacement, width):
        if not 0 < width < ndisplacement <= system.shape[0]:
            raise ValueError("invalid displacement border")
        self.tail = np.arange(ndisplacement - width, ndisplacement)
        self.core = np.delete(np.arange(system.shape[0]), self.tail)
        a = system[self.core][:, self.core].tocsc()
        a.eliminate_zeros()
        b = system[self.core][:, self.tail].toarray()
        self.c = system[self.tail][:, self.core].toarray().astype(np.longdouble)
        d = system[self.tail][:, self.tail].toarray().astype(np.longdouble)
        print("core", a.shape, a.nnz, flush=True)
        self.lu = splu(a)
        # Each column [ -A^-1 B ; I ] cancels the core equations, including
        # the auxiliary equations. The reduced metric is D - C A^-1 B.
        self.z = self.lu.solve(b).astype(np.longdouble)
        a = a.astype(np.longdouble)
        for i in range(width):
            for _ in range(2):
                r = b[:, i] - a @ self.z[:, i]
                self.z[:, i] += self.lu.solve(r.astype(float))
        s = d - self.c @ self.z
        if not np.all(np.isfinite(s)) or np.any(s.diagonal() <= 0):
            raise ValueError("nonpositive protected energy")
        scale = 1 / np.sqrt(s.diagonal())
        scaled = scale[:, None] * s * scale[None, :]
        lam, v = np.linalg.eigh(np.asarray((scaled + scaled.T) / 2, float))
        self.info = dict(
            border=width,
            min_eigenvalue=float(lam[0]),
            max_eigenvalue=float(lam[-1]),
            skew=float(np.linalg.norm(scaled - scaled.T) / np.linalg.norm(scaled)),
        )
        print("schur", self.info, flush=True)
        if lam[0] <= width * np.finfo(float).eps * lam[-1]:
            raise ValueError("dependent protected modes")
        self.transform = scale[:, None] * v / np.sqrt(lam)
        self.reduced = self.transform.T @ s @ self.transform

    def solve(self, rhs):
        x = self.lu.solve(np.asarray(rhs[self.core], float)).astype(np.longdouble)
        r = self.transform.T @ (rhs[self.tail] - self.c @ x)
        y = self.transform @ np.linalg.solve(
            self.reduced.astype(float), r.astype(float)
        )
        out = np.empty(len(rhs), np.longdouble)
        out[self.core] = x - self.z @ y
        out[self.tail] = y
        return out
