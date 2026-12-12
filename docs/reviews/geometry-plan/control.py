"""Independent physical-coordinate P2 tetrahedra, no native control data."""

import itertools
import json
import sys
from pathlib import Path

import numpy as np
from skfem import (
    Basis,
    ElementTetP2,
    ElementVector,
    FacetBasis,
    LinearForm,
    MeshTet,
    asm,
    condense,
    solve,
)
from skfem.models.elasticity import lame_parameters, linear_elasticity


def fem(n, shear, taper):
    y = np.linspace(0, 1, n + 1)
    mesh = MeshTet.init_tensor(np.linspace(0, 2, 2 * n + 1), y, y)
    mesh.p[2] *= 1 + taper * mesh.p[1]
    area = 1 + taper / 2
    elem = ElementVector(ElementTetP2())
    basis = Basis(mesh, elem)
    fixed = basis.get_dofs(lambda x: x[0] == 0).all()
    face = FacetBasis(mesh, elem, facets=mesh.facets_satisfying(lambda x: x[0] == 2))
    axis = 2 if shear else 0

    @LinearForm
    def traction(v, w):
        return v[axis]

    k = asm(linear_elasticity(*lame_parameters(1000.0, 0.3 if shear else 0.0)), basis)
    f = asm(traction, face)
    u = solve(*condense(k, f, D=fixed))
    assert abs(f[axis::3].sum() - area) < 1e-10
    assert abs((k @ u - f)[fixed[fixed % 3 == axis]].sum() + area) < 1e-8
    center = np.array([2.0, 0.5, 0.5 + 0.25 * taper])
    at = np.where(np.max(abs(basis.doflocs.T - center), axis=1) < 1e-12)[0]
    assert len(at) == 3
    return float(u @ f / 2), float(u[at[axis]])


def main(folder, taper, refs):
    for shear in (False, True):
        values, tips = zip(*refs[taper, shear])
        print("P2 tetrahedra", taper, shear, values, tips, flush=True)
        if not shear:
            assert max(abs(x / (0.001 * (1 + taper / 2)) - 1) for x in values) < 1e-8
        for kind in range(5):
            energies = []
            for h in range(1 + int(shear)):
                path = folder / f"case-{taper}-{kind}-{str(shear).lower()}-{h}.json"
                energies.append(
                    json.loads(path.read_text())["result"]["strain_energy_n_mm"]
                )
            # At the loaded face the physical centerline is (v,w)=(1/2,1/2).
            cells = json.loads(path.read_text())["result"]["sampled_cells"]
            points = []
            for c in cells:
                if c["patch"] != 1:
                    continue
                xyz = [np.linspace(*iv, 3) for iv in c["domain"]]
                for loc, u in zip(itertools.product(*xyz), c["u_mm"], strict=True):
                    if loc == (1.0, 0.5, 0.5):
                        points.append(u)
            assert points and np.max(np.ptp(points, axis=0)) < 1e-10
            err = points[0][2 if shear else 0] / tips[-1] - 1
            assert abs(err) < (0.05 if shear else 1e-8)
            print(kind, energies, energies[-1] / values[-1] - 1, err)
            if not shear:
                assert abs(energies[-1] / values[-1] - 1) < 1e-8
            else:
                # Engineering screen only. Independent discretizations.
                assert abs(energies[-1] / values[-1] - 1) < 0.05
                assert energies[-1] >= energies[0] * (1 - 1e-7)


if __name__ == "__main__":
    refs = {
        (t, s): [fem(n, s, t) for n in (2, 4, 6)]
        for t in range(2)
        for s in (False, True)
    }
    for taper in range(2):
        main(Path(sys.argv[1]), taper, refs)
