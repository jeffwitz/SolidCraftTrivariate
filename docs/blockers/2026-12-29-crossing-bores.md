# Crossing bores and solver migration

**Partially resolved on 29 December.** The [shared dispatcher](../capabilities/operation-dispatch.md)
now handles an isolated pair in box stock, including the public crossing.
The original separated-only constructor retains its refusal. Two blind
crossing floors, unproved tangencies and oblique tools remain outside this
contract. The historical sketch and field replays are preserved. Keep
the previous column solver until the separate migration checks below pass.

## Original obstruction

Capability. The signed single-frame route needs parallel cutters. The
two-frame route needs an interior stock plane separating the cutter
extents. Both checks reject the public crossing. The second rejection
is exercised by `cargo test --test separated_sweeps`.

For the supplied perpendicular axes, use centred coordinates and write
the two boundaries as x² + z² = R² and x² + y² = r². The same x must
satisfy both equations on the trim. For R > r > 0 neither full cylindrical
patch extends across the trim as an exposed face. Stitching along
a rectangular section would hide the wrong material. Keeping both full
faces would also let a pressure act across a void.

A next construction would need a certified spatial intersection, a
cover of its two trimmed sides by valid parent charts, and face lineage
through every split. Reuse the certified approximation contract when
exact rational charts are unavailable. Check the two normal directions,
volume and oriented load integrals before enabling this in the host.
No sampled polyline, duplicated parent or automatic FEM substitution
is admitted. The current restriction is independent of the face picker.

The original column mode is still needed for saved studies with loaded
step grading. Native partial shoulder grading does not detect every
full-edge concavity. Before retiring that path, compare saved settings,
loaded face sets, reactions and energies on both routes, preserve the
complete revision and obtain approval for the removal. The
[module review](../plans/2026-12-28-module-review.md) is not evidence
of equivalence.
