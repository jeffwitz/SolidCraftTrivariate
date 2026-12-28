"""Extreme Ritz pairs of the diagonally scaled matrix actually factored."""

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, eigsh
from cvxopt import cholmod, matrix


def spectrum(lower, factor):
    diagonal = lower.diagonal()
    if not np.all(diagonal > 0):
        raise ValueError("nonpositive stiffness diagonal")
    root = np.sqrt(diagonal)
    sym = (lower + sparse.tril(lower, -1).T).tocsr()
    start = np.random.default_rng(20261224).standard_normal(len(root))

    def apply(x):
        return (sym @ (x / root)) / root

    def inverse(x):
        rhs = matrix(root * x)
        cholmod.solve(factor, rhs)
        return root * np.asarray(rhs).ravel()

    def extreme(op, reciprocal):
        a = LinearOperator(lower.shape, matvec=op, dtype=float)
        lam, vec = eigsh(a, k=1, which="LA", v0=start.copy(), tol=1e-9)
        value = float(1 / lam[0] if reciprocal else lam[0])
        x = vec[:, 0]
        error = float(np.linalg.norm(apply(x) - value * x) / abs(value))
        if not (value > 0 and error < 1e-5):
            raise ValueError(("unresolved Ritz pair", value, error))
        return value, error

    high, high_res = extreme(apply, False)
    low, low_res = extreme(inverse, True)
    return dict(
        high=high, low=low, high_res=high_res, low_res=low_res, kappa=high / low
    )
