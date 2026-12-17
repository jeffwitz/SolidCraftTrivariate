"""Reopen the frozen FEM state in its own NGSolve environment, without solving."""

from hashlib import sha256
from pathlib import Path
import sys
from time import monotonic

import numpy as np


def von_mises(s):
    dev = s - np.trace(s, axis1=-2, axis2=-1)[..., None, None] * np.eye(3) / 3
    return np.sqrt(1.5 * (dev**2).sum(axis=(-1, -2)))


def check_archive():
    results = Path(__file__).resolve().parents[2] / "docs/results"
    hashes = {
        "P5.npy": "615814d55d6a018783e56e44e4102dbac97ff8a4b1a1a7d9cbff8c60699f7238"
    }
    for manifest in ["physical-thb/fem.sha256", "crossed-localization/run.sha256"]:
        for line in (results / manifest).read_text().splitlines():
            digest, name = line.split(maxsplit=1)
            if name in {
                "L5.msh",
                "P3.json",
                "P4.json",
                "P3-probes.npy",
                "P4-probes.npy",
            } or manifest.startswith("physical-thb"):
                hashes[name] = digest
    if len(hashes) != 11:
        raise ValueError("incomplete FEM manifest")
    for name, digest in hashes.items():
        if sha256(Path(name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    return hashes


def main():
    from fem import system, stress, n

    hashes = check_archive()
    start = monotonic()
    mesh, fes, g = system("P5")
    if mesh.ne != 179655 or fes.FreeDofs().NumSet() != 995340:
        raise ValueError("unexpected FE discretization")
    g.vec.FV().NumPy()[:] = np.load("P5.npy")
    xyz = np.load("probes.npz")["xyz"]
    x = xyz.reshape(-1, 3)
    mp = mesh(*x.T)
    if (mp["nr"] < 0).any():
        raise ValueError("lost FEM station")
    inversion = np.linalg.norm(n.CF((n.x, n.y, n.z))(mp) - x, axis=1).max()
    sigma = stress(g, True)(mp).reshape(xyz.shape[:-1] + (3, 3))
    saved = np.load("P5-probes.npy")
    error = np.linalg.norm(von_mises(sigma) - saved) / np.linalg.norm(saved)
    if not (error < 1e-9 and inversion < 1e-6 and np.isfinite(sigma).all()):
        raise ValueError((error, inversion))
    np.savez(
        sys.argv[1],
        sigma=sigma,
        inversion_mm=inversion,
        relative_vm=error,
        seconds=monotonic() - start,
        ngsolve=n.__version__,
        state_sha256=hashes["P5.npy"],
    )
    print("P5 inversion (mm), relative VM difference", inversion, error)


if __name__ == "__main__":
    main()
