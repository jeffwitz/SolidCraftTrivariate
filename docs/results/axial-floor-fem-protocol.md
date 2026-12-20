# Locked whole-solid FEM comparison: selective smoothness on the rear sweep

Claim, base `57812bdb`. This follows the [unloaded rank
screen](physical-trace-budget.md), not a new THB level. No native change,
geometry or material change, article edit, stress recovery or claim about
optimal automatic smoothing. Source C5 and earlier fields are exposed.
No tuning on them. Preserve the immersed and prior failed controls.

## Six full spaces, two loads

Use both complete L0 meshes H and A of that screen, its exact clock audit,
common top and base, stencils, nodal coordinates and all the untouched
cells. Require the proven product sweep in the plug. Select **all and
only** its internal axial joins (192 H, 180 A, including 12 triangles).
The mantle, all lateral joins, fillet, openings and rest remain C⁰. No
selection from stresses. Construct a complete global space, not just the
supported variations. For each mesh:

* 0: existing corrected C⁰ including adapted upper fit.
* b: necessary matched C⁰ control. On every vertex edge of the selected
  sweep interpolate its two vertex gradient fits by s(t)=3t²−2t³ instead
  of t, in every incident element. Extend the difference with the edge's
  transverse linear hat (including into the retained side). Nothing else
  changes. This makes the lift smooth across layer planes without equating
  fitted gradients at neighbouring vertices. No new displacement unknowns.
* 1: use exactly b's lift and constrain **all** axial Q2 nodal lines,
  also those on the perimeter, to the physical simple-knot C¹ spline with
  h-weighted common endpoints. Transfer the nodal map into all incident
  cells and the one-ring stencil. Check rank by construction, affine
  completeness and physical C⁰ everywhere, full first derivatives on the
  selected faces. No requirement or assumption that 1 is a subspace of 0;
  it must be a subspace of b. Include the b→1 difference separately.

Use the matched displacement-study P and U definitions, E=70,000 MPa,
ν=0.33, fixed base. P: uniform −1 MPa on the horizontal top. U: zero
load, full top z = −0.001235415760227482 mm; tangential motion free.
No recentering of the prescribed displacement. Integrate every cell with
Gauss 6 per direction and repeat with 4 (Duffy only for wedge integration).
Primary q6. Report unknowns, SPD, time, peak RSS (15 GiB per run),
approximate condition ratios (diagnostic, diagonal scaling and explicit
basis; no time-parity inference). Use projected support masks and check
stationarity, forces, work, traces relative to prescribed value and
affine reproduction <1e−8; positive sampled Jacobians, volume and loaded
area within 1e−4 relative to the archived H, quadrature response shift
<0.1%, local stress tensor variation <1% by group. Check the Galerkin
ordering of b and 1, and cross-check H0 against a separately assembled
original Bernstein L0 solve. Report failures, no silent corrections.

## Independent controls and stations

Use the existing checked NGSolve L4/L5 whole-solid meshes and P and U
coefficient vectors (locally enriched, **not** polynomial degree 4/5).
Require original tensor recovery and unique strict new tetrahedron and
fitted owners. Report L4/L5 spread. Primary global comparator: L5 P energy,
absolute L5 U reaction. Require <1% relative error, independently of
local qualification. Retain the exposed opening A/B profiles (per-line
VM target <3%) and exposed 2,220 round sites as regression diagnostics.
No reinterpretation of failed round qualification.

**New physical sites** start from all 34 original directed footprint
arcs, not the fitted stresses or any mesh inverse. Use parameter fractions
0.173, 0.391, 0.643, 0.827. Let q be the point and n the unit inward
planar normal. For each δ = 0.32 and 0.86 mm take (q+δn, y_floor+δ)
inside the plug, (q−δn, y_floor+δ) in adjacent material and
(q−δn, y_floor−δ) next to the wall; also take (q+0.63n,y_floor+s)
for s = 2.67, 3.31, 5.69, 6.27, 7.61, 7.89 mm on opposite sides of
the axial joins. Coordinates are (x,y,z) with q in (x,z). Keep all sites,
no point replacement. Separate four populations (plug lip, adjacent lip,
wall, layers) and split each into band and end turns (the two four-arc
fans). Reserve the end groups and A until the executable is committed.
Report any non-unique or outside group as refused, not a smaller sample.

For every group, report pooled relative Euclidean differences of the raw
stress tensor, VM and displacement, sampled VM peak magnitude and physical
station shift. L4/L5 tensor spread >5% leaves that group unresolved, even
if the fitted scores look good. In resolved groups require both stress
differences ≤10%, and no deterioration >2 percentage points relative to
0 of the same layout. For any superiority conclusion require all groups
resolved, gates passed and smaller tensor differences across groups and
loads, including vs b for a smoothness claim and H0 for a layout claim.
Differences smaller than control spread are not decisive. No wall peak
or fatigue inference. If unresolved retain the outcome; no new references
without a separate freeze.

At q6 solutions integrate actual two-sided jumps on **all** internal faces
with independent 5×5 rule (Duffy on triangular caps). Report area-normalized
RMS of strain, traction, W difference, mean of half stress-jump :
strain-jump, max gap and peak sampled traction by selected, lateral,
mantle and remaining faces. Verify normal reconstruction and homogeneous
energy identity. On 1 require maximum selected traction <1e−7 MPa and
all-face displacement gap <1e−9 mm. Record any jump migration. Kinematic
pass is never FEM validation. Archive raw fitted displacements and raw
tensors for re-evaluation. Stop before THB and before a manuscript edit.
