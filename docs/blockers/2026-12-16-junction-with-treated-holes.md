# Three-edge joints after separate perimeter and hole treatments

**Update for plugin 0.6.27.** The bounded rational retry recovers the
0.5 mm longitudinal round at the junction opposite the sketch arc.
At 0.25 mm both a round and a bevel recover with the smallest grid
denominator meeting the spacing bound. The next power of two still
overflowed when combined with the exact strip.
All three previous operations survive. The 0.5 mm longitudinal bevel
at the next corner reaches the span certificate after the shared
direction retry and still refuses. Adding another partial top treatment
after a successful longitudinal edit can also reach this limit. See
`longitudinal_edit_replays_prior_fitted_hole_overflow` in
`tests/three_incident_edges.rs` and the saved sketch under
`tests/regressions/three_edge_replay/`.

## Initial observations with plugin 0.6.26

The moving-section joint works on the untreated perforated extrusion.
On the plate used for the operation tree check, the first failure when
adding it later can occur in an earlier, independent cap operation.
The native source has a rounded exterior sketch corner, a through circle
and a through spline loop. The top has a tangent-chain fillet on the
outer arc and its two straight neighbours, a circular hole chamfer and
a spline hole fillet, each 0.5 mm.

Two checks on copies of the saved native definition isolate the issue.

1. Add a longitudinal round or bevel at a remaining straight corner.
   The section planner changes the support partition. Replaying all three
   earlier end treatments can exceed the common integer representation
   or return `native_cap_cell_inconclusive` before a new end pick.
2. Begin with the original perforated sketch, treat the longitudinal
   edge and both incident end rails, then restore the other cap
   treatments. The joint itself replays and exports. Exchanging the
   order of the hole operations does not reliably recover the whole
   history. Either hole can be the first failing operation.

This is a downstream partition and certification issue. The observations
do not prove a folded cell or insufficient physical clearance. Do not
silently omit the earlier operations, change their dimensions or accept
an unproved span. The next investigation is to isolate the hole and
perimeter support strips before combining their end maps, retaining
the untouched traces at partial interfaces. No owner decision is needed
to investigate that construction.
