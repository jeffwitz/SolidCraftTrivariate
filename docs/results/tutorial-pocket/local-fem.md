# Local FEM reference for the pocket

The [frozen protocol](../pocket-local-fem-protocol.md) at 7cd85ff9 stopped
after two consecutive passes. See [measurements](local-fem.json) and
[original study](README.md). These are changes under local refinement,
not bounds on the error relative to continuum elasticity.

Gmsh remeshed one quarter of the 8 × 8 × 7.2 mm block with a centred
1 mm radius, 1.8 mm deep pocket and 0.0625 mm lip radius. Both symmetry
planes constrain normal displacement. The base is fixed and the flat top
carries −1 MPa along z. The material has E = 70 GPa and ν = 0.33.
Independent scikit-fem P2 displacements on straight tetrahedra and a
CHOLMOD solve give the following results. Integral totals include all four
quarters. The remote size target stays at 0.65 mm while both circular
edges target one third of the wall size.

| Wall µm | Free DOFs per quarter | Energy N·mm | Mean top z µm | Probe MPa |
|---|---:|---:|---:|---:|
|120|42990|0.002883265|−0.0953867|0.81981|
|80|74201|0.002883161|−0.0953840|0.81843|
|55|135389|0.002883196|−0.0953854|0.81745|

| Change | Energy % | Mean % | Probe % | Relative L² % | P95 MPa | Max MPa |
|---|---:|---:|---:|---:|---:|---:|
|120 → 80|0.00360|0.00284|0.169|1.061|0.01900|0.299|
|80 → 55|0.00119|0.00151|0.119|1.034|0.01748|0.424|
|Limit|0.1|0.1|1|2|0.020|none|

Normalize changes by the newer value or discrete norm. Compare unsmoothed
von Mises on 28,994 common material points per pair on a 0.02 mm grid
at x = 4 + 1e−8 mm, |y − 4| ≤ 2 mm and z ≥ 3.4 mm. Reflect this scalar
across y = 4, including the probe at y = 3, z = 2.7 mm.
The maximum change increases near the sharp floor at y = 3.01, z = 5.39 mm.
Neither peak convergence nor remote mesh accuracy is established.

All levels pass residual, balance, volume and area checks. The finest
reaction is 60.453609 N and volume is 455.141479 mm³ against 455.139793 mm³
from CAD. The earlier full FEM (56,706 free DOFs) energy exceeds the new value by 0.0338%.
The unchanged [IGA fields](budget.md) differ by −0.123% for C⁰ and −0.041%
for selective C¹. See [maps](../../rtd/tutorials/pocket-local-reference.png)
and [meshes](../../rtd/tutorials/pocket-local-mesh.png).

## Reproduce

Prepare the environment and IGA inputs in build/pocket-review following
[the budget study](budget.md). Run from the repository root.

```bash
uv pip install --python build/fem-env/bin/python cvxopt==1.3.3 matplotlib
export PYTHONPATH=scripts OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2
for i in 120 080 055; do
  build/fem-env/bin/python scripts/experiments/tutorial_pocket_local.py build/local-fem/$i 0.$i
done
build/fem-env/bin/python scripts/experiments/tutorial_pocket_local_check.py build/local-fem 120 080 055
build/fem-env/bin/python scripts/experiments/tutorial_pocket_local_maps.py build/local-fem build/pocket-review docs/rtd/tutorials 120 080 055
```
