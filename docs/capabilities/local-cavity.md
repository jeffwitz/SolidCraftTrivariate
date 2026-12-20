# U2a — Insert a removal inside a protected compiled core

Kind: Capability. Opt-in operation on an untreated [U1](canonical-sweeps.md)
solid. No solver budget, new schema, host routing, tolerance or default change.

* Replace only the central column fan. Retain the complete outer collar
  (parent IDs, controls, knots and physical lineage). Insert one top through
  or blind `sketch_layers_v2` removal as an annulus and, if needed, a disk.
  The existing two-dimensional joins are immutable, not just their edges.
* Require a convex protected polygon, compatible cycle counts, strict
  one-turn removal hull inside that polygon and a positive-weight regular
  rational bridge with a closed-cube determinant and condition proof at 50.
  Use quantized rational input without approximation. An off-station floor
  may change the inner clocks, never the outer parents. No global repair.
* Reject other histories, lost identities, multiple openings, failed proofs,
  overflow, unpaired faces or stale revisions atomically. Use a volumetric
  field, not the product derivative rule on non-level interfaces.
* Qualification: 50 admitted seeded inputs and their moved/scaled copies,
  exact locality, independent measure and STEP checks, refusal and atomic
  replay tests, and an affine-field and elasticity check. No minimum-count,
  stress convergence or timing claim. This is not the crossed C5 builder.

## Construction and proof

`NativeFeature::insert_sweep_cavity` consumes the single complete removal
record. The protected interfaces come from the physical lateral columns of
the stored solid. Require a single closed convex cycle of affine joins,
including collinear subdivisions. The number of protected sides must be
even, at least six, and divisible by the number
of source charts. Split only the inner arcs. Validate their single turn
and use positive-weight rational hulls inside all supporting half-planes,
with up to six dyadic proof subdivisions (no new knots). Only cyclic
correspondences are tried, ordered by squared endpoint displacement. Reject
if none certifies. The optional upper round or bevel additionally requires
the [circular rim contract](local-rim-surgery.md).

Let H be the extrusion height and m the existing number of layers. Leave
outer axial stations at kH/m. For a blind cut with floor z=f, associate f
with the closest *interior* station i, breaking ties towards the base. Move
only the inner heights to kf/i below i and f+(k-i)(H-f)/(m-i) above.
Interpolate between the two rails in homogeneous coordinates. XY and all
weights are independent of height. Thus every fibre has strictly positive
height increments. The 3D determinant certificate proves positive planar
orientation as well. Cancellation of paired sides and the nested, simple
oriented boundaries give winding one on the annulus and zero outside it;
the separately certified disk fills the section under the floor. No
singular boundary is admitted. For a through cut there is no disk and no
height shift. Match all vertical traces, not just projected endpoints, and
check every span after packing. The unchanged collar's knots are also the
annulus clock; it is **not** generally the physical height at the bore.

This is geometric locality, not yet incremental computation: reopening or
changing a removal recomputes the original stock before replay and checks
the materialized body. It does not choose a fresh partition for the cut.
`recompile_sweep` preserves the stock definition and removal identities;
clear the rim before `remove_sweep_cavity`. One extra chamfer or fillet
uses the two different heights of the annulus in the end transition.
An oversized treatment fails without enlarging the protected region.
The existing volumetric C0 route reads these spans, even without a rim.
No automatic activation or mixed native persistence.

Build `compiled_sweep` and `physical-grid-cells` in release. Run
`cargo test --release --test canonical_sweeps --test local_rim` and
`SCT_CAVITY_FULL=1 SCT_SWEEP_OCCT=/path/to/sweep-occt PYTHONPATH=scripts:scripts/experiments python3 -m unittest discover -s tests -p test_local_cavity.py -v`.
The full suite keeps all 64 draws (58 distinct definitions) and their
transformed copies, uses an independent quadrature/measure check, and
checks STEP and elasticity on six named configurations. A pressure
reaction and work balance do not qualify local stress accuracy.
