# Capability · Planar material overlay

The opt-in [column builder](layered-columns.md) uses the existing history
and sketch frame. The B-rep is verification data only. Keep the disjoint
nesting and convex half-plane constructions. For intersecting boundaries
replace the two-event construction with one oriented boundary graph.

1. Certify simplicity and orientation separately for every source loop.
   Use reduced positive-weight rational spans. Discard strictly separated
   control boxes. If two curved spans have overlapping control boxes,
   also try the exact boundary separation proof on the two whole loops.
   Only a successful subdivision certificate excludes all contacts.
   Discard the refined proof copy and keep the original source parameters.
   For remaining pairs require an affine line and a curve
   with rational, simple line roots of degree at most two. An event at a
   curved knot needs opposite one-sided signs. Reject vertex contacts,
   overlaps, triple events and unresolved pairs. No distance tolerance.
2. Restrict on the union of each span's events. On an open interval all
   other memberships are constant. Classify its midpoint by winding,
   replacing curves by chords only in hulls excluding that point.
   The owner's interior is on the left. Replay the vertical material
   intervals on each side, retaining the operations that authored the
   caps. A raised addition must stay inside the stock. Refuse missing
   footprints and disconnected vertical material.
3. Drop boundaries between identical bands. Follow each remaining edge
   with material on its left, independently per band. Require unique
   continuation and closure. Assign clockwise cavities to the innermost
   surrounding component and certify the resulting profiles.
4. Before chart construction record each source entity, original span,
   restricted interval and its incident columns. A single authored span
   can be exposed on one interval and shared on another. Verify coverage
   separately on both sides, including orientation and partial heights.
   Require every column reachable through paired positive-area regions.
   Multiple valid but separated solids fail the single-body contract.
   Keep the physical-height P1, storage, interface and native body audits.
   No alternative route after a failed certificate.

The same predicates apply to a pocket through an edge or corner, overlapping
cuts, stepped surfaces and holes through raised stock. An isolated bore
inside a level uses the nesting path. Exactness is relative to the quantized
history. Geometry and closed-span map checks do not qualify a field or solve.

Run `cargo test --profile iter --offline --locked --test layered_columns --test transverse_contours`.
The seeded overlay test checks 50 translated, turned and rescaled profiles
against independent cut areas and material membership. Include nested bores,
four crossings and atomic near misses. Use the existing transverse STEP
comparison for the public history replay. With FreeCAD Python and
SolidCraft CLI, run `python3 scripts/check_material_overlay.py target/iter/examples/layered_section /tmp/sct-overlay-check`
on seven additional histories and their transformed copies. No held-out
coverage claim.

## Combined operations

`cargo test --test mixed_overlay` checks the three public removal
histories from the review of `26737152c`, 50 seeded combinations of
a crossing notch with nested curved tools under frame, depth, radius
and scale changes, and internal contact, intersection and external
contact refusals. Check material membership and volume independently.
The prototype from the owner's review archive supplied the separation
idea and patch. The production version limits it to overlapping nonlinear
span boxes. No new approximation, replay or analysis policy.
