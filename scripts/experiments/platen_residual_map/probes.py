"""Independent Q2 observations in design XZ,Y order."""

import numpy as np
import scipy.sparse as sp
from scipy.interpolate import BSpline
from native_domain import setup
from material_intervals import require

ARMS = ("bulk", "cart", "offset")


def grid():
    d, j, t, stage = setup()
    s = []
    for a, b in d.box:
        breaks = np.linspace(a, b, int(np.ceil(b - a)) + 1)
        s.append(
            BSpline(
                np.r_[a, a, breaks, b, b], np.eye(len(breaks) + 1), 2, extrapolate=False
            )
        )
    return d, j["material"], t, stage, s


def moduli(mat):
    nu = mat["poisson"]
    mu = mat["young_mpa"] / (2 * (1 + nu))
    return 2 * nu * mu / (1 - 2 * nu), mu


def fields(stage, q):
    s, E, *_ = stage
    ny = len(s[1].c)
    n = E.shape[1] * ny
    full = [np.load(f"{arm}Yq{q}.npy").reshape(-1, 3) for arm in ARMS]
    bulk = np.stack([u[:n] for u in full], axis=-1)
    coeff = E @ bulk.reshape(E.shape[1], -1)
    require(np.isfinite(coeff).all(), "invalid coefficients")
    return coeff.reshape(-1, ny, 3, len(ARMS)), [u[n:] for u in full]


def identity(s):
    return sp.eye(len(s[0].c) * len(s[2].c), format="csr")
