"""Spatial checks for the shoulder study. Coordinates in mm, stress in MPa."""

import numpy as np
from parts import part


def sites(k):
    if k.startswith("rim-"):
        from spline_cases import probes

        return probes(k)
    if k in ("diameter", "chord"):
        from cross_sites import probes

        return probes(k)
    if k in ("pocket", "boss"):
        from level_sites import probes

        return probes(k)
    if k in ("M", "M3", "M4", "M5", "M6", "M7", "M8"):
        from cycle_sites import probes

        return probes(k)
    d = part(k)
    rings = [(0.82, 1.3), (0.82, -1.3), (1.18, -1.3), (0.67, 3.1), (1.33, -2.7)]
    return np.array(
        [
            [
                d["x"] + r * d["r"] * np.cos(t),
                d["y"] + r * d["r"] * np.sin(t),
                d["H"] + z,
            ]
            for r, z in rings
            for t in (np.arange(24) + 0.37) * np.pi / 12
        ]
    )


def fields(k, displacement, gradient):
    mu = 210000 / 2.6
    stress = mu * (
        gradient
        + gradient.transpose(0, 2, 1)
        + 1.5 * np.trace(gradient, axis1=1, axis2=2)[:, None, None] * np.eye(3)
    )
    dev = stress - np.trace(stress, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
    vm = np.sqrt(1.5) * np.linalg.norm(dev, axis=(1, 2))
    return dict(
        sites=sites(k).tolist(),
        displacement=np.asarray(displacement).tolist(),
        stress=stress.tolist(),
        vm=vm.tolist(),
    )
