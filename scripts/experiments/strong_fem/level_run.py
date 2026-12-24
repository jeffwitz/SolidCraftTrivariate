"""Loaded two-level bodies and whole-system physical checks."""

from pathlib import Path
import json
import sys
import numpy as np
from level_body import verify
from level_trace import layers
from shoulder import sample
from iga import solve
from stiffness_spectrum import spectrum


def patch_test(K, xyz, volume):
    scale = np.max(np.abs(K).sum(axis=1))
    errors = []
    for e in np.eye(3):
        for v in (np.broadcast_to(e, xyz.shape), np.cross(e, xyz)):
            x = v.T.ravel()
            errors.append(np.linalg.norm(K @ x) / (scale * np.linalg.norm(x)))
    # Exact uniaxial strain and engineering shear energies, without the 1/2.
    mu = 210000 / 2.6
    lam = mu * 1.5
    energy = []
    for i in range(3):
        for j in range(3):
            u = np.zeros_like(xyz)
            u[:, i] = xyz[:, j]
            x = u.T.ravel()
            ref = (lam + 2 * mu if i == j else mu) * volume
            energy.append(abs(x @ (K @ x) / ref - 1))
    if max(errors + energy) > 1e-8:
        raise ValueError(("affine verification", errors, energy))
    return dict(rigid=max(errors), energy=max(energy))


def run(k, n, aligned, order):
    if k in ("diameter", "chord"):
        import cross_body
        import cross_trace

        d = cross_body.verify(k)
        study = cross_trace.layers(d, n, aligned)
        spectral_order = 8
    else:
        d = verify(k)
        study = layers(d, n, aligned)
        spectral_order = 4
    if order == spectral_order:
        study["spectrum"] = spectrum
    study["audit"] = lambda K, xyz: patch_test(K, xyz, d["V"])
    tag = "aligned" if aligned else "nested"
    row, xyz, u = solve(k, n, order, study)
    row.update(sample(k, study, np.vstack((u, xyz.T))))
    print(
        k,
        tag,
        n,
        order,
        row["work"],
        row.get("spectrum"),
        row["patch_test"],
        flush=True,
    )
    Path(f"{k}-{tag}-{n}-{order}.json").write_text(json.dumps(row, allow_nan=False))


if __name__ == "__main__":
    for case in sys.argv[1:]:
        for n in (4, 6, 8):
            run(case, n, False, 4)
        run(case, 8, False, 6)
        run(case, 8, True, 4)
