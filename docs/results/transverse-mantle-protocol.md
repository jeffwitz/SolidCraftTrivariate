# Locked claim: add transverse freedom on both sides of the blind lip

Base `e0a9f061`, [prior restriction](../blockers/2026-12-20-cubic-axial.md).
All past fields, locations and thresholds are exposed. New whole-solid
nonhierarchical fitted solves; no remeshing, change to materials, support,
loads, thresholds, production, paper, THB or immersed controls. Keep the
[axial comparison](cubic-axial.md) intact. Commit this before building or
measuring; commit both implementation and scorer before opening fitted
results, including held-out A and turns. Do not select by solved fields.

## Fixed construction and controls

* Both complete H and A; use the [cubic c/s](cubic-axial-protocol.md) and
  quadratic 0 fields and records at q6 and q4 by hash. Add **one identical
  bank** to c (d) and s (e), respectively. No removal or tuning. Mantle
  stays C⁰. On e keep the three axial product joins C¹ exactly as on s;
  never impose a directional derivative across the re-entrant edge.
* Start at **all** mantle faces touching the blind-floor end of the sweep.
  On both incident section tiles at the floor take a shared cubic mode
  along the mantle edge, cubic modes on the two section edges departing
  from it, plus an interior section mode. Merge by entity and orientation;
  close each enriched trace into **every** incident cell on either side
  of this section (including toward the pocket front in the outer solid).
  On quads use the odd cubic vanishing at 0, 1/2 and 1 in the chosen
  direction times the transverse Q2 nodal shape. Interior mode is radial
  (section parameter across from the mantle, not a Cartesian normal).
  On triangles use the cubic antisymmetric barycentric edge polynomials
  and the complete interior bubble. Keep the same vertex fits as c/s;
  new shapes do not change any old Q2 nodal value.
* On every participating reference interval starting from the floor
  plane use the two cubic Hermite functions with zero first jet at the
  remote end. One shared floor value, one independent interior mode per
  incident axial side. Enforce C⁰ on the entire trace, not just vertices.
  At a plane with no adjoining material on one side there is no extension
  there. Refuse missing or ambiguous incidence, incomplete closure, change
  to a prescribed face, inconsistent orientation or a failed inclusion.
  No further rows of elements. Budget: ≤1% extra **whole-solid** free
  DOFs relative to the parent (d/c, e/s) on each layout and load. Also
  report e vs c and 0, local dimensions, estimates, time and memory; no
  equal-time or equal-local-dimension assertion.
* Check independence, affine preservation, c ⊂ d, s ⊂ e ⊂ d, full column
  traces including derivatives where selected. At least 50 seeded
  transformed manufactured stacks with both topologies, reversed clocks,
  trace/gradient and projection checks, refusal without input mutation.
  Retain analytic and sampled arguments separately.

## Frozen readings and gates

Same C5, E = 70000 MPa, ν=.33, clamp, P top −1 MPa, U no other load,
free tangential slip and top z = −0.001235415760227482 mm. q6 primary,
q4 repeat, q5 face diagnostics on every interior face, same rules as
[the cubic trial](cubic-axial-protocol.md) and [mechanical gates](axial-floor-fem-protocol.md).
Include equilibrium, work, supports, affine and basis-column residuals
<1e−8, displacement gap <1e−9 mm, e selected peak traction <1e−7 MPa,
15 GiB per run, positive sampled determinants, relative area and volume
agreement <1e−4, q4/6 response <0.1%, group tensor shift <1%, nested
Galerkin ordering at both orders. P energy and U absolute reaction within
1% of N1 and L5. Record jumps in strain, traction, W, J, sampled peaks
and displacement/VM/stress, opening VM lines (<3%) and prior rim controls.

Read four independent **archived** FEM meshes and vectors (no new FEM
fit): N0/N1 graded, L4/L5 old. Keep both entire prior panels (`old`,
`fresh`) as regressions; primary `reserve` is a third disjoint panel of
1,632 points: same [station construction](floor-oracle-protocol.md#locations)
on all 34 sketch arcs at fractions .137, .283, .619, .869; distances
.43 and .74 mm in the three quadrants; .68 mm inward for depths 2.58,
3.42, 5.76, 6.22, 7.64, 7.86 mm. Same band/end split. Require old readback
within 1e−8 absolute, strict FEM and fitted owners per prior studies,
no point moves or removal. Retain all raw point fields, coefficient vectors
or digests for archived inputs. No information transfer between panels.

**Target:** the central outer lip (band-adjacent), with the corresponding
axial field as control, separately for both layouts/loads. Grade every
group as before: relative pooled Frobenius tensor spread N0/N1 >5%
unresolved, otherwise both raw tensor and VM differences to N1 ≤10%,
neither worsens >2 percentage points vs 0 **or its own parent**. Keep
both verdicts and the full L pair separately. A target gain must be lower
against both N0 and N1; call it separated only if the drop exceeds the
spread on **both**. Report separately whether the mantle traction RMS
decreases vs the parent and vs 0, and whether the central layer and inner
lip checks are retained. For adoption require budget and numerical checks,
target pass and separated gain for both loads/layouts, mantle RMS below
both, no unresolved or failed groups, prior regression and opening checks
passing. No ranking from a jump alone or unresolved reference. Stop and
report failures, no retuning or new hierarchy.
