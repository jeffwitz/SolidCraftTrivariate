# Partial walls at loaded concave fillets

**The variable-pressure step and the laterally loaded annular boss pass
the primary comparison. The free termination remains unqualified.**
This is an external Python study of three synthetic solids. No design
volumes were added for meshing. The Rust column field still requires
straight vertical extrusions.

## Scope and controls

[Protocol](transfer-protocol.md) at c3182cdc7, before measurement.
Step first, boss held back. Same R2 fillet and two transverse jet
constraints as the [smooth cubic comparison](cubic.md). Use two
longitudinal elements per native span on the strip side and four on the
other. The covered wall stops at z=7 while the taller column continues
to z=11. For the third specimen the step ends on y=10 and a 3 mm thick
shelf extends to y=14. The shelf has two additional material parents in
both sharp and treated designs. This is a planar free end. There is no
collision with a second fillet and no runout.

* Geometry. Rust replay checked structure and orientation. Independent
  FreeCAD construction and two-way material differences gave zero
  measured missing and excess volumes for all three treated bodies.
  Their volumes are 858.584073, 5098.601018 and 990.584073 mm³.
  Exact Bernstein signs of the homogeneous Jacobian numerator on
  14, 56 and 17 closed spans locate zeros only on the designated
  contact lines (2, 8 and 2 spans). Sampling does not replace that check.
* Traces. Insert the two missing simple knots into each coarse rational
  row, applying the row weights before insertion and dividing by the new
  weights afterwards. The finer controls depend on the coarse controls.
  This enforces displacement continuity without imposing normal slope
  equality. No penalty, mortar space or Nitsche term. This construction
  requires nested knots and compatible homogeneous traces.
* Independent coefficient check. Restrict each coarse Bernstein face
  by de Casteljau and compare geometry, weights and every condensed
  displacement numerator with both fine faces. Maximum normalized
  coefficient discrepancy 8.89e-15 or less over 96/144, 96/144 and
  112/168 subfaces at levels 8/12. The prolongation contains an identity
  on the retained unrestricted rows, witnessing full column rank.
  All factorizations succeeded. These checks cover the tested spaces.
* Boundary conditions. Bottom clamped throughout. Both end rollers
  for the varying pressure, only y=0 for the shelf. Annular top traction
  +1 MPa in x gives 75π N and moment 825π N mm about y. Reflect across
  y=0 and use antisymmetry across x=0. Only x force and y moment survive
  full assembly. Net vertical pressure force on the other parts is −50 N.
  An initial step reaction audit failed by 0.00785 N in y because
  it discarded forces on dependent nodes. We now transfer them to
  the masters before reading restraints. Same equations and thresholds.
  All relative solve residuals are below 2e-12.

## Non-affine controls

Manufactured stress from the original smooth field, free sides and
clamped base. Integrate the exact stress against each test gradient.
The near-contact diagnostic is the larger of maximum component and
von Mises differences divided by the sampled exact component peak,
in percent. These columns use 10⁻⁶ of the last cell, 21 approach
directions and three longitudinal positions per cell. They differ
from the physical probes used for acceptance below.

| Part | Level 8, strip, no rows | One | Both | Level 12, both | Level 12 neighbour | Integrated stress L2 %, 8 → 12 |
|---|---:|---:|---:|---:|---:|---:|
| Step | 9228.83 | 0.0398 | 0.0118 | 0.00127 | 0.00017 | 0.001363 → 0.000377 |
| Boss | 8766.97 | 0.0305 | 0.0176 | 0.01257 | 0.05786 | 0.005196 → 0.004690 |
| End | 9228.83 | 0.0397 | 0.0118 | 0.00145 | 0.00017 | 0.001307 → 0.000361 |

The two-row fields improve in integrated stress. The boss neighbour
has a larger near-contact error at level 12 than at level 8 (0.03943%).
Local monotonicity does not follow from the integrated test.

## Loaded comparisons

E=210000 MPa, ν=0.3. Reuse the full cubic probe union, both sides of
the wall, 13 stations per longitudinal span and 875 interior section
points at those stations. Add 125 seeded shelf points. No excluded
contact band. Peak and point columns take the worst of the tensor,
von Mises and tangent metrics, each normalized by its own reference
peak. Energy and displacement errors are percentages. The peak and
point limits are 2% and 5%. Each global limit is 0.5%. Finest reference
changes must stay below 1% locally and 0.5% globally.

| Part | Level | Free | Energy | Interior displacement | Shelf | Peak | Point | Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| Step | 8 | 11856 | 0.050 | 0.201 | — | 0.487 | 6.487 | Fail |
| Step | 12 | 21776 | 0.035 | 0.138 | — | 0.057 | 0.965 | Pass |
| Boss | 8 | 11448 | 0.057 | 0.077 | — | 0.228 | 4.020 | Pass |
| Boss | 12 | 21024 | 0.030 | 0.038 | — | 0.017 | 1.067 | Pass |
| End | 8 | 14136 | 0.034 | 0.136 | 1.283 | 2.228 | 16.069 | Indeterminate |
| End | 12 | 25888 | 0.016 | 0.087 | 1.020 | 2.542 | 15.957 | Indeterminate |

At level 12, derivatives on the contact line at 50 stations give
maximum component differences to FEM of 0.411%, 0.625% and 9.910%.
The two strip limits differ by less than 4e-8% of the reference peak.
The maximum spread including neighbours is 0.640%, 0.560% and 4.957%.
For the termination that spread peaks at (10,10,7), the free end.
There the worst tensor discrepancy on the end section is 9.231%
before including the derivative limit. Increasing quadrature order
from 6 to 9 leaves all verdicts unchanged. Relative energy changes
are below 6e-13. Stored entries at order 6 are 12584045, 11978050
and 15192113, with scaled condition estimates 340678, 369390 and 321775.
There is no timing claim.

## Independent references

Use the prior T6 section plus harmonic perturbation for the step.
For lateral bending the independent T6 meridian solves for radial,
axial and circumferential amplitudes a, b and c. Multiply a and b
by cos θ and c by sin θ. Circumferential strain amplitude is
(a+c)/r. The two angular shear amplitudes are ∂ᵣc−(a+c)/r and
∂zc−b/r. The integrated load pairs a−c with πr on the annulus.
The first harmonic suffices by rotational symmetry and linearity.
Sizes 0.05, 0.025 and 0.0125 mm. The final two solutions differ
locally by at most 0.318% on the step and 0.2635% on the boss.

For the free end use quadratic tetrahedra on the independent FreeCAD
STEP, sizes 1, 0.7 and 0.5 mm. The two finest solutions differ by
23.635% in tensor stress and 0.965% in shelf displacement. Both exceed
the reference limits. The raw comparison also fails. The worst tensor
difference occurs near (10.033,6.259,6.561), away from the free end.
The first Gmsh lookup returned a slightly exterior local coordinate
for 431, 404 and 345 points. Re-inverting neighbouring elements found
a containing element for every one, with maximum barycentric excess
below 9e-15 on those witnesses. No point was dropped or moved.

## Supplemental free-end diagnostics

[Graded FEM protocol](end-stability.md) at 5c9dfaf7f, frozen after
the unstable comparison. Independent quadratic tetrahedra with 113121
and 224380 free components concentrate around the arc and the shelf.
Every physical point has a containing element. The two references
differ by 0.022% in energy, 0.066% in interior displacement, 0.307%
on the shelf and 10.338% in the worst local stress metric. The last
value still fails the 1% stability gate. Against the finer one, level
12 differs by 0.060%, 0.154%, 1.670% and 7.362% respectively.
The shelf displacement failure now has a stable comparison.

[Exploratory IGA grading](end-grading.md) at b68f7d618 resamples the
same displacement probes with symmetric end grading. Geometry unchanged.
All 504 trace restrictions agree within 8.89e-15, rank 53632, residual
2.33e-12. Against the coarser graded reference, errors are 0.047% in
energy, 0.109% in interior displacement and 1.066% on the shelf.
Against the finer one these become 0.025%, 0.069% and 0.858%. This
reduces the shelf error but still fails the 0.5% target, at over
twice the primary unknown count. Stop here. See the
[termination blocker](../../blockers/2026-12-26-free-end.md).
No release change or general statement about free ends follows.

## Replay

From this directory use Python with NumPy, SciPy, Gmsh, CVXOPT/CHOLMOD
and SymPy. Set FC to the FreeCAD Python executable and P and SYM to
the Python environment with those packages. Keep assertions enabled.

```sh
bash cad.sh
bash replay-transfer.sh
```

The review bundle provides the CAD inputs, including the independent
end STEP, so the first command can be omitted there. Inspect the saved
summary with `python3 transfer_summary.py`. The full replay regenerates
the reference arrays and raw reports. The last two displacement
diagnostics are stored in graded-report.json and shelf-graded-report.json.
Raw contact and wall samples are never averaged across volumes.

A second run in a clean directory produced the same position and
displacement arrays for all nine primary solves and the same Tet10
displacements at all three reference sizes. The first-harmonic grid
and solution agreed exactly on replay. The supplemental end-grading
recipe is separate. Its addition preserved the six original control
grids and all baseline coefficient audits.
