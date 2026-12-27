# Claim · Horizontal face comparisons

See the [protocol](protocol.md) frozen in e1d9039bd and the independent
continuation in 1f29d96da. The three public designs are synthetic.
All 320, 320 and 224 interior probes were located in each independent
mesh. No excluded samples. No stress claim. Elasticity is linear,
isotropic and static. The command solves on a checked native body.
The independent mesh comes from the SolidCraft STEP. No foundation,
body force, imported solver mesh or shared stiffness assembly.

## Initial run

The FEM changes between 3 and 2 mm in energy and displacement were
1.145% and 1.233% on the seat, 0.316% and 0.618% on the flange and
0.522% and 1.339% on the pocket. None qualifies on this reference.
An initial 3 mm flange solve also exhausted scalar assembly storage.
Two 2 mm solves then exhausted it even after smaller indices. All
levels completed after coalescing three-component blocks and building
the reduced lower triangle directly within the same triplet byte budget.

## Finer reference

Final FEM change from 1.6 to 1.4 mm, then cubic field at 2 mm compared
with the 1.4 mm FEM. Errors in percent, each gate applied separately.

| Loaded cap | Force magnitude N | FEM energy | FEM displacement | IGA energy | IGA displacement | Status |
|---|---:|---:|---:|---:|---:|---|
| Annular seat | 54.78152 | 0.260 | 0.641 | 0.148 | 0.714 | Indeterminate |
| Top annulus | 703.71675 | 0.063 | 0.181 | 0.171 | 0.315 | Pass |
| Pocket floor | 1106.26548 | 0.089 | 0.222 | 0.090 | 0.322 | Pass |

Each relative reaction imbalance is below 1e-8. See [all measurements](measures.txt).
Each group gives the number of probes followed by mesh label, half work
in N mm, relative energy difference and relative vector norm difference
in percent. T means quadratic tetrahedra, C means the smooth cubic field.
The two comparable changes on the seat do not establish which
discretization dominates the discrepancy.

## Reproduction

Use the installed study to generate the original, unedited designs. In
a fresh directory ROOT put each original host STEP in host/NAME.step and
its matching native body at NAME.body.json. Use the actual installed
SolidCraft exports, never the native STEP as the FEM input. The public
source histories are in tests/regressions/closed_arc_columns/cases.
Use Python with NumPy 2.4.4, SciPy 1.17.1, Gmsh 5.0.0, CVXOPT 1.3.3
and one BLAS thread. From this directory, with SOLVER pointing at the
release build and ROOT absolute, run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 reference.py "$ROOT" counterbored_plate flange_6_holes rounded_pocket_blind
tool=../../../tools/column-elasticity/face_replay.py
python3 "$tool" "$SOLVER" "$ROOT/counterbored_plate.body.json" feature-3
python3 "$tool" "$SOLVER" "$ROOT/flange_6_holes.body.json" feature-2
python3 "$tool" "$SOLVER" "$ROOT/rounded_pocket_blind.body.json" feature-2,feature-3,feature-4,feature-5,feature-6,feature-7
python3 compare.py "$ROOT" "$ROOT/counterbored_plate.body.json" "$ROOT/flange_6_holes.body.json" "$ROOT/rounded_pocket_blind.body.json"
```

The six embedded visualizations are separate installed-workflow tests
at 4 mm. The comparison above only covers the original dimensions.

## Separate load-local diagnostic

Frozen in a533178bc after the failed comparison. Reuse all 320 probes.
The independently graded pair now changes by 0.10743% in energy and
0.17525% in displacement. The cubic field at 3 mm with its pressure
footprint and axial refinement has 143673 scalar coefficients before
clamp elimination. Its half work is 0.0003522500 N mm versus
0.0003541791 N mm. The relative reaction imbalance is 1.69e-15.
Energy error **0.54466%**, vector displacement error **0.61404%**.
Both fail. The original and finer global comparisons remain unchanged.
See [measurements](local-measures.txt) and the
[stop note](../../blockers/2026-12-27-annular-pressure.md).

```sh
python3 local.py "$ROOT"
python3 "$tool" "$SOLVER" "$ROOT/counterbored_plate.body.json" feature-3 --resolve-load
python3 local.py "$ROOT" "$ROOT/counterbored_plate.body.json"
```
