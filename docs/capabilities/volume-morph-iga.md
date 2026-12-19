# Offset-guided spline volumes on through strips

**Capability · numerical prototype only**, `scripts/experiments/volume_morph_iga`.
The guides actually set internal knot surfaces and field supports. This
is not an offset applied to the CAD, a tool path, an unrestricted U-spline
implementation or a fresh partition of the entire solid from its sketches.

## Admission and construction

`offset_layers.build(source,pairs,walls,pitch)` consumes a fitted complex
as single-span rational cubes in the existing `affine_space` cubic sample
representation, oriented whole-face contacts, labelled boundary seeds and a
positive guide depth in model units. No CAD edit, proximity welding, solver
or stress data in the builder. Work on a copy.

* Recover positive cubic Bernstein ordinates and a shared site quotient.
  Propagate separable denominator factors tangentially across oriented
  contacts. Only multiply an affine homogeneous fibre by a quadratic gauge;
  do not fit higher degrees by interpolation. Reject repeated faces,
  disagreeing traces or weights, inconsistent gauge cycles and excess degree.
* Follow opposite faces of regular parallel, strictly increasing straight
  fibre bundles between two different wall labels. Ignore singular cells,
  direction changes, cycles and already used branches. Greedy order is by
  face index, not feature identity. A shared column changes only if **all**
  incident uses request the same oriented string with the same wall pair.
  Otherwise prolong the old column. Refuse an empty plan or a grazing seed.
  This is a conservative local substitute for the planar [ancestry
  test](boundary-morph.md), **not** a 3D medial skeleton or saddle filler.
* At the sixteen transverse stations on a wall, estimate the intercept of
  the offset tangent plane along unit fibre direction `e`: `pitch/|n·e|`.
  Choose the smaller request at a shared column and cap at one quarter
  of its length. These are control targets, not point interpolants. The
  actual guide surface need not be equidistant. In a one-cell traversal
  both guides drive the same volume; otherwise split each end cell only
  and use a one-third transition at its non-wall end. Keep the middle,
  including its old interfaces. No morph through a change in branch.
* Replace each live axial cubic by a clamped cubic with two double knots
  at 1/3 and 2/3. Interpolate the distances on a control line by monotone
  Hermite segments with harmonic-mean internal slopes. Use the same eight
  basis functions for position and displacement. Replace two interior
  controls by six, keeping endpoints shared. Elsewhere restrict the old
  cubic by knot insertion, including beside an unsplit neighbour. Reuse an
  old C1 string only where a common convex two-row relation holds at all
  sixteen sites and the substitutions agree. No smoothing by averaging
  incompatible jets. A C0 contact is not promoted by refining its interior.
* Geometry extraction is nonnegative with unit row sums, using local
  rational Bernstein weights. Conversion to the existing interpolation
  ordinates is for assembly only. Free sites have independent coefficients;
  on an active line the original two interior degrees are **replaced**, not
  superposed. The numerical clamp and rail restriction is a separate,
  possibly signed field transformation. Not a proof of local minimal
  support, linear independence on every element or analysis suitability.

## What the checks mean

**Geometry.** In the ideal admitted strip all fibres are parallel, with
unchanged transverse projection and end surfaces. Positive weights constant
along each fibre give a convex combination of strictly increasing axial
coordinates. Hence each fibre covers the same interval once. This argument
assumes the original fitted atlas was valid and regular there. The code
screens the hypotheses numerically, not with an exact proof. No certification
of the disposable guides. Unlabelled physical faces are not offset seeds.

**Map.** Verify strict control ordering, shared traces, positive interior
quadrature determinants and physical end recovery. Preserve the old singular
rails and their metadata; no new closed-box regularity certificate. No repair
of an extreme transverse compression. Relative numerical screens include
1e-11 for weight consistency and extraction, 1e-9 for fibre alignment,
1e-10 of model size for face gaps, 1e-9 for value and 1e-7 for relative
first-jet readback. These are experimental checks, not CAD tolerances.

**Mechanics.** Full clamp and one constant traction. Use the existing rail
compatibility constraints and graded quadrature, sparse elasticity and
scaled Cholesky (residual screen 1e-8). This does not establish integrability
for new singular maps or accuracy. The face reader evaluates all active
columns at 4 × 4 points per original contact and per new join, using the
actual child map on each side. Its stress jump is the Frobenius norm of the
one-sided tensor difference, **not** a physical peak, traction error or
continuous bound. Read `contacts.json` even if both solves completed.

On the retiled bevelled crossing with guide depth 0.8 mm, 275 wall pairs
select 401 end cells, with 550 wall-side and 252 transition knot surfaces.
The two load solves run, but **do not use these stresses**. The extreme
jump at the old 838/842 contact is at the projected spline turn; one side
has no layer and the other is layered tangentially to the contact. Preserve
this failure. The next construction needs to replace the compressed
partition across that turn, not simply insert more knots inside it.
No FEM or immersed comparison, THB result or default change.

## Reproduction

Use the [full crossing setup](../../scripts/experiments/full_jet/README.md)
through `domain.py` in a private folder, keeping its `PYTHONPATH`, `R`,
MKL and BLAS settings. Only `feature.json`, `auto.json` and `job.json`
are consumed; no stored displacement or reference stress. Use Python 3.12,
NumPy 2.5.5, SciPy 1.18.1 (`BSpline.insert_knot` required), SymPy, Matplotlib
and LP64 MKL. From that folder:

```bash
U=$R/scripts/experiments/volume_morph_iga
export PYTHONPATH=$U:$PYTHONPATH MPLBACKEND=Agg
ruff check "$U"
python3 "$U/test_offsets.py" -v
python3 "$U/test_crossing.py" -v
python3 "$U/crossing.py" 0.8 5 7
python3 "$U/check_layers.py" 0.8 u7.npy
python3 "$U/sections.py" 0.8 -20
```

Keep the same depth and inputs for all three scripts. `layers.pdf` and
`layers.png` are piecewise-linear cuts of sampled analysis faces, not a
geometry export. Tests include 50 seeded inclined slab pairs and transformed
copies, independent plane distances and dense rank, curved hanging trace,
analytic uniaxial traction, near misses without mutation and transformed
full geometry. The full integration test skips without the archived input.
