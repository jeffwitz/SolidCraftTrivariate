"""Sampled local complementary-energy gap on the +Z submodel box."""

import json
from pathlib import Path
import numpy as np
from scipy.linalg import null_space
from affine_space import rule, evaluate_field


def reconstruct(x, w, stress, traction, mat):
    """Fit a symmetric affine tensor with div=0 and prescribed top traction."""
    nu = mat["poisson"]
    young = mat["young_mpa"]
    if not (-1 < nu < 0.5 and young > 0 and np.all(w > 0)):
        raise ValueError("invalid metric")
    shape = np.column_stack([np.ones(len(x)), x])
    # Tensor coefficients indexed by monomial, i, j and independent unknown.
    t = np.zeros((4, 3, 3, 24))
    for k, (i, j) in enumerate(zip(*np.triu_indices(3))):
        t[:, i, j, k * 4 : k * 4 + 4] = t[:, j, i, k * 4 : k * 4 + 4] = np.eye(4)
    div = sum(t[k + 1, :, k] for k in range(3))
    space = null_space(np.vstack([div, t[:3, :, 2].reshape(9, 24)]))
    base = np.zeros((3, 3))
    base[:, 2] = base[2, :] = traction
    a = np.einsum("nk,kijm,ml->nijl", shape, t, space)

    def metric(s):
        hydro = (
            np.einsum("nii...->n...", s)[:, None, None]
            * np.eye(3).reshape((1, 3, 3) + (1,) * (s.ndim - 3))
            / 3
        )
        return (np.sqrt(1 + nu) * (s - hydro) + np.sqrt(1 - 2 * nu) * hydro) * np.sqrt(
            w / young
        ).reshape((-1,) + (1,) * (s.ndim - 1))

    u, _, rank, _ = np.linalg.lstsq(
        metric(a).reshape(-1, len(space.T)), metric(stress - base).ravel(), rcond=None
    )
    if rank != space.shape[1]:
        raise ValueError("insufficient samples")
    coeff = t @ (space @ u)
    coeff[0] += base
    delta = np.einsum("nk,kij->nij", shape, coeff) - stress
    return coeff, float(np.linalg.norm(metric(delta)))


def check(folder, name, center, radius, q):
    if radius <= 0 or q < 2:
        raise ValueError("invalid box")
    from trace_submodel import Transfer

    field = Transfer(folder, name, center, radius)
    (load,) = field.job["loads"]
    x, w = rule(q, 3)
    x = x * [2, 2, 1] - 1
    s = np.empty((len(x), 3, 3))
    for i, idx, param in field.locate(center + radius * x):
        s[idx] = evaluate_field(field.cells[i], param, field.mat, stresses=True)[1]
    coeff, gap = reconstruct(x, w * 4 * radius**3, s, load["vector_mpa"], field.mat)
    return dict(
        name=name,
        radius_mm=radius,
        q=q,
        gap_sqrt_n_mm=gap,
        coefficients_mpa=coeff.tolist(),
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("name")
    parser.add_argument("--center", nargs=3, type=float, required=True)
    parser.add_argument("--radius", type=float, required=True)
    parser.add_argument("--order", type=int, default=8)
    args = parser.parse_args()
    print(
        json.dumps(
            check(
                args.folder, args.name, np.array(args.center), args.radius, args.order
            ),
            allow_nan=False,
        )
    )
