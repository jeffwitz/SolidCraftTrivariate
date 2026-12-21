# Protected layout for outer round edits on a shared crossing

Kind: Capability. Scope: the [shared crossing](canonical-crossing.md), an
equal outer round on the upper end of a rectangular extrusion with two
crossing polynomial openings. This is a geometric construction, not a
speed, solver accuracy or coverage claim. The earlier unprotected J3-R
and connectivity controls are unchanged.

This is the radius-only implementation of [U0-E](../decisions/2026-12-21-deform-before-repartition.md).
The diagonal motion is a construction for this geometry, not a prescription
for every edit. A failed deformation has no repartition fallback here.

## Design and layout

* R is the requested physical radius. A is a layout size, in the same
  units and on the same nanometre lattice. On initial compilation A = R
  by default. `compile_native(recipe, guide=A)` also accepts a common
  exact `int` or `Q` in mm before compiling a planned family. No automatic
  choice of an optimal size or guarantee over an interval of radii.
* `compile_edit` replays the saved revision before using A. On the start
  face the four bisectors run through the stock corner, the first wall
  at setback d, then the bulk at A. Recover A from the span vertices at
  **all four** miters, not the control polygon, an identifier, a study or
  a mutable previous radius. This is just a proposal: require canonical
  data, the digest, regenerated parents, exact extracted nets, orientations
  and owners to agree. No added wire field, history cache or analysis copy.
  The SolidCraft and FieldCraft editors use the same path. `revise` alone
  is a recipe operation, **not** an edit of saved parents.
* Use A for the opening turn widths, subdivisions, internal webs and
  stations; R for all contacts, clearance, material, supports, STEP and
  load area. With other dimensions fixed, preserve ordered parent spans,
  face maps including orientations and design owners or refuse. Other
  dimensions still require all proofs. Preservation is not yet qualified
  for them; a replay alone does not demonstrate compliance with U0-E.

## Diagonal transport

In a section measured inward from a wall and down from the top plane, the
circle centre is `(R,R)`. The common vertex of the three quadrilaterals
is `(3R/5,3R/5)`. Both follow the bisector. Rebuild the **entire** meridian
at the requested radius, including the two half-height lanes and the thin
wall at d. Moving the circular arc alone can skew the thin first lane or
compress the core. At a miter both in-plane directions follow their wall.

For Δ = R − A, carry the matching bulk trace inward by Δ. Move the top,
middle and bottom levels of that trace down by 0, Δ/2 and Δ respectively.
The adjacent wall has the same bottom contact height across both lanes.
Keep the far trace of the next cell fixed. The tensor construction
interpolates these displacements; there is no accumulated edit drift.

When R < A the contact segment grows. Holding its internal cuts fixed
would put all the growth into the first and last cells. For each of the
two in-plane axes let `[a,b]` be the original interval between the centers.
Map each station `t` on the contact and its adjoining traces to
`a + Δ + (t − a) (b − a − 2Δ)/(b − a)`. Keep the old internal stations
outside the moving band. For R ≥ A move only the endpoints and incident
traces. Both rules reduce to the identity at A.

As the first wall approaches half the radius its two underlying lanes
become symmetric. For R < A, move the meridian seam from the old circle
parameter 1/2 towards 5/12 (a rational convergent of tan(π/8)), with
fraction `(d/R − d/A)/(1/2 − d/A)`. This is a free internal split of an
**exact** quarter circle, not an approximation of the boundary. The split
and longitudinal transport are proposals, not proofs of quality. Together
they correct the overstretched end cell of the shrinking-miter regression.

Require `0 < 2d < min(A,R)`, room on the stock and at the floor, separated
turns, no crossing of a fixed station on growth, and the original certified
opening budgets. Refuse an unsupported chart or unproved change without writing a
revision, replanning silently or shortening R. Geometry is exact on the
quantized round; the original opening approximation contract still applies.

## Independent gates

1. **Validity.** Repeat the J3-R incidence, material and boundary proofs
   including exact cylinder identities, miters, planar supports and original
   sketch checks. Compare independent oriented complexes on the full control.
2. **Regularity.** Positive weights, strictly positive determinant and
   κ₂(J) ≤ 50 on every extracted closed unit cube, using the existing
   rational derivative enclosures and subdivision. Samples do not certify
   a map. Failure refuses this construction, not the ideal solid.
3. **Analysis.** Rebuild the actual [fitted space](linked-thb.md). Reuse
   [assembly products](shared-thb-assembly.md) only under their own input
   checks, including affine correction on neighbouring supports. Compare
   matrix structure, all blocks and loads against assembly without the
   cache. Do not infer reuse of numerical factors, adaptive marks or
   solutions, or conditioning of the stiffness matrix, from the map bound.

Use the [linked Python paths](linked-thb.md#integration-checks) and tests:

```bash
python3 -m unittest -v test_protected_rim
SCT_CROSS_OCCT=/absolute/path/to/occt python3 -m unittest -v test_protected_rim.Protected.test_edit
```

The first command covers 50 seeded rectangular transitions, both directions
of radius change and their translated, rotated, scaled images. Check exact
quadric restrictions, analytic volume by horizontal slices, fixed base,
incidence and refusals. Also check the small-radius miter and its relative
longitudinal stations under shrinkage. These are collar tests, not 50 new
crossing histories. The second adds the entire native crossing, independent oriented
pairing, a change which loses a sheet without protection, L0 Gauss-4 cold
comparison, STEP with transformed copy and restoration after reopening.
