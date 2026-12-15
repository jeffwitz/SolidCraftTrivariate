# Capability | Geometry-directed quadrature and field constraints

The native geometry API now owns the exact local Jacobian classification.
Constructors can call `BezierCellView::map_class()` on their output.
`NurbsBody::certified_spans(budget)` derives a plan from the current body,
including exact conforming restrictions. The certified Rust Q2 path consumes
this plan without needing a model name or a quadrature choice from the user.
No certificate is persisted or reused after an edit. A negative decision
for this analysis profile does not invalidate a CAD model.

## Independent geometry checks

Use parameters u,v,w in [0,1]. Take y=v, z=w(1+b v), b=0 or 1. This gives
a square or trapezoidal cross section of area A=1+b/2. For every fixed
(v,w), the first volume fills [0,H] and the second fills [H,2] linearly.
The following table defines x in the first volume.

| Index | Map | H | First x |
|---|---|---|---|
| 0 | regular | 3/4 | uH |
| 1 | simple edge | 1 | u² + u(1-u)v |
| 2 | simple vertex | 1 | u² + u(1-u)(v+w)/2 |
| 3 | quadratic pole | (v+w)²/4 | uH |
| 4 | simple pole | (v+w)/2 | uH |

The Jacobian is (1+b v) times the u derivative of x. For cases 1 and 2
that derivative is 2u(1-a)+a for a=v or (v+w)/2. Thus each interval is
covered monotonically, with a collapsed interval only at v=w=0 for poles.
The outer physical solids coincide exactly. The regular partition has
a different interior surface from every singular variant. An early generator
used a homogeneous denominator too small for the middle pole control,
truncating a half integer. Certification rejected that net. Denominator 16
represents all controls exactly.

The seeded test checks all five classes on 50 translated, cyclically
rotated and scaled sets. Only the two untransformed solids are solved.
All native control nets and incidence data are compared before and after.

## Controls and reproduction

Clamp x=0, apply 1 MPa on x=2, E=1000 MPa. Under axial traction with
Poisson ratio zero the exact displacement is (x/1000,0,0) mm, energy
A/1000 N mm. All maps lie in the polynomial Q2 space. Under z traction
with Poisson ratio 0.3 use a separate P2 tetrahedral solve in scikit-fem
at three mesh sizes, 12n³ elements for n=2,4,6. The free displacement
counts are 600, 3,888 and 12,168 respectively. The quadratic node lattice
has 4n+1 layers of (2n+1)² points and one layer is clamped. The mesh is built directly
from the physical dimensions. Compare energy and the loaded component at
(2,1/2,1/2+b/4) mm, which is a shared node in both discretizations.
Check reactions, integrated volume and residual. For transverse loading
check nondecreasing energy under h refinement and screen both final
observables at 5% relative to the finest FEM mesh. This is a regression
screen on finite meshes, not a bound on continuum error or local stress.

```sh
export SCT_PAIRS="$HOME/solidcraft-artifacts/geometry-plan"
mkdir -p "$SCT_PAIRS"
cargo test --profile iter --lib -- mechanical_job::polynomial nurbs_body::map_class extracted_space::quadrature
python3 -m venv "$SCT_PAIRS/venv"
"$SCT_PAIRS/venv/bin/pip" install scikit-fem==12.0.2
OPENBLAS_NUM_THREADS=1 "$SCT_PAIRS/venv/bin/python" docs/reviews/geometry-plan/control.py "$SCT_PAIRS"
```

Files case-b-index-shear-level.json contain the native body, input job
and result. The Boolean indicates transverse loading. The last index is
the uniform refinement level passed separately to the solver.

## Observed regression checks

The [raw output](observations.txt) lists the three FEM energies and
centerline displacements followed by each map index, Q2 energies,
signed relative final energy and displacement differences. The 30 Rust
solves used automatic integration at order 8. The 12 FEM solves did
not read native geometry or matrices. Both axial controls reproduced
the analytic solution within the test thresholds. The largest relative
linear residual was below 1e-12.

| Transverse loading | Square | Trapezoid |
|---|---:|---:|
| Maximum energy gap to regular partition at h0 | 6.3934% | 2.8914% |
| Maximum energy gap to regular partition at h1 | 0.3562% | 0.2032% |
| Maximum h1 energy gap to finest FEM | 1.1033% | 1.0837% |
| Maximum h1 loaded displacement gap to finest FEM | 0.8952% | 0.9231% |

The largest h1 energy gaps to FEM occur at the quadratic pole. Even the
regular partition differs from FEM. A coarse Q2 solution can depend on
the partition despite a small algebraic residual. The checks do not cover
arbitrary maps, pointwise stresses at singularities, or general CAD edits.
