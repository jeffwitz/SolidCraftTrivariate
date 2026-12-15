# Does refinement reduce the visible patch mismatch?

This is one tutorial case. See the [global protocol](../pocket-traction-protocol.md)
and [additional probe](../pocket-probe-protocol.md). The latter was specified
after the global comparison. The retained feature and job match the protocol hashes.

## What changes with h

Rust Q2 C⁰ with automatic Gauss/Duffy at order 8 uses the same five CAD
parents throughout. Face sampling below is separate from volume integration.
For each paired face we integrate the squared norm of (σ₁ − σ₂)n using a
common unit normal and physical area weights, divide the sum by the total
sampled area and take the square root. There is no averaging of field values
across a seam. The original screen showed von Mises stress, a different quantity.

| Level | Internal faces | All RMS MPa 4×4 | Between parents MPa 4×4 | Between parents MPa 8×8 | Energy N·mm |
|---|---:|---:|---:|---:|---:|
| h0 | 24 | 0.20569 | 0.23810 | 0.25777 | 0.002833586 |
| h1 | 252 | 0.07442 | 0.09072 | 0.12610 | 0.002869041 |
| h2 | 2256 | 0.03554 | 0.05914 | 0.05973 | 0.002879653 |

Both parent series decrease. Sampling sensitivity is substantial at h1.
Every sampled displacement jump is below 5.49e-20 mm (limit 1e-10).
The observation is consistent with a connected displacement field whose
gradients have different traces. The diagnostic does not establish a finite
continuous surface norm near a singular rail.

## Independent check

Gmsh OCC cuts and rounds a cylinder opening independently. The nominal
volume is 455.13979 mm³. Straight tetrahedra approximate this geometry.
scikit-fem assembles quadratic displacements with the same clamp and traction.
Mean z displacement follows from external work divided by signed total force.

| Mesh size mm | Tetrahedra | Free displacement DOFs | Volume mm³ | Top area mm² | Fz N | Energy N·mm | Mean z mm |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 4274 | 20,661 | 455.17629 | 60.49381 | −60.49381 | 0.002882436 | −9.52969e-5 |
| 0.65 | 12208 | 56,706 | 455.15211 | 60.47359 | −60.47359 | 0.002884171 | −9.53861e-5 |

Fine FEM (56,706 free DOFs on the full solid) differs from the native loaded area (60.45344 mm²) by 0.033%.
Its free residual is below 1e-8. The h2 energy differs by 0.157% relative
to fine FEM. All three global checks pass. The h2 mean is −9.52685e-5 mm.

At (4, 3, 2.7) mm, von Mises traces span 0.74935–1.08178 MPa at h0,
0.78708–0.84341 at h1 and 0.81669–0.83097 at h2. We kept the ties at
refined cell boundaries. Independent FEM gives 0.81730 and 0.82240 MPa.
This point is distinct from the interactive click in the tutorial.
Neither this probe nor the global checks validate a peak at the lip.

## Reproduce from the repository root

Use a fresh output directory. The optional FEM packages are only needed
for the independent check. See iga.json and fem.json for individual samples,
residuals and forces.

```sh
cargo build --release --locked --example solve_polynomial_native
mkdir -p build/pocket-review
cp docs/results/tutorial-pocket/{feature,job}.json build/pocket-review/
uv venv --python /usr/bin/python3 build/fem-env
uv pip install --python build/fem-env/bin/python numpy==2.5.5 scipy==1.18.1 gmsh==4.15.2 scikit-fem==12.0.2 meshio
PYTHONPATH=scripts build/fem-env/bin/python scripts/experiments/tutorial_pocket_iga.py build/pocket-review
OPENBLAS_NUM_THREADS=1 build/fem-env/bin/python scripts/experiments/tutorial_pocket_fem.py
python3 scripts/check_traction_jump.py
```

## Recreate the side-by-side tutorial section

Follow the commands above to obtain h2.json. Then run from the same root.

```sh
uv pip install --python build/fem-env/bin/python matplotlib
export PYTHONPATH=scripts OPENBLAS_NUM_THREADS=1
build/fem-env/bin/python -c 'from experiments.tutorial_pocket_fem import solve; solve(.65,"build/pocket-review/fem.npz")'
build/fem-env/bin/python scripts/experiments/tutorial_pocket_section.py build/pocket-review docs/rtd/tutorials/pocket-section-comparison.png
```

The [section protocol](../pocket-section-protocol.md) specifies the positive
X trace. The plot samples at x = 4 + 1e-8 mm to resolve ties numerically,
using pixel centres on a 0.02 mm YZ grid. Newton inversion locates points
on the native maps. The independent calculation uses barycentric coordinates
to evaluate the linear gradient of each tetrahedron's quadratic displacement.
The von Mises invariant is computed after evaluating the tensor. No projection
or averaging is used across faces. The difference panel excludes locations
where one discretization has no material. The ring marks the original
two-sided probe, evaluated separately at x = 4 mm.
