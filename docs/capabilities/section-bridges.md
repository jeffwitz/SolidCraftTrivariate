# Whole-wall bridge proposals (P3 polygonal slice)

**Capability, explicit comparison only.** `section_patches::search::plan_with_bridges`
uses the [P2 intake, support guards, search and order](section-search.md).
Audited straight stock, possibly concave, and isolated polygonal through
openings at actual height. Only strictly convex openings are paired. Other
openings remain obstacles. No default, second closer, new wire format,
curved proxy, alteration to a saved body or analysis admission. Exact on the
input lattice. Input, orientation, representability and P1 refusals stand.

## Finite comparison class

* Reorient hole vertex sequences counterclockwise, retaining the original
  walls. For each unordered pair of eligible openings consider **all** wall
  pairs, not just nearest ones. With CCW edges `b→a` and `d→c`, the material
  polygon `a,b,c,d` must be strictly convex. It then lies in the exterior
  half-plane of each source wall. Reject outline contact, contact with any
  third opening and enclosure of a third opening, even without edge contact.
  Rank by exact squared segment distance; ties follow input traversal.
* Choose at most one pair per unordered opening pair. No reused wall or
  positive-area overlap. Include incomplete and disconnected sets, as well
  as cycles. `bridge_inventory` reports the ordered authored wall pairs,
  distinct from winning layout or body. Exhaust all nonempty sets through
  four holes. Above that size retain the first 256 compatible sets in
  nearest-first depth-first order, then up to 24 by descending cardinality
  with stable ties. Report truncation explicitly. The empty set is P2,
  always run first with all its slots intact.
* Each pair adds only `b→c` and `d→a`. Temporarily exchange successors to
  recover group outlines. Use the P2 material-interval separator between
  independent groups. Preserve the physical loops for the sole L1 `attempt`.
  Internal cuts, including those bounding a central region, have no design
  identity. No requirement for a central cell of a particular type.
* One proposed set of spokes per group. If short of inner sites, bisect the
  longest free wall, not a bridge cut. Search cyclic matchings using outer
  vertices and sites 2/12 through 10/12. Keep all chamber corners. Minimize
  residual three-sided regions, then estimated angle warning and maximum
  stretch, retaining warned and ordinary prefix states separately. Spokes
  may share an outer site; L1 handles the remaining faces. Floating costs
  in the intrinsic similarity frame are solely a proposal heuristic.
  A placement failure is recorded, not a proof of invalid geometry.
* Rebuild even the most promising candidate through L1. Apply its exact
  oriented coverage and regularity proofs, both D8 checks, and [the same
  actual tensor refinement and closed-domain proof](section-refinement.md).
  Keep each trial, stop status and selected index. A certified choice does
  not imply optimality over possible cuts or placements; graph exhaustion
  does not imply slide exhaustion. Identical arrangements need only one
  closure. No time-based stop or additional tolerance.

## Boundaries

No solver, mechanical result, release claim, guaranteed downstream treatment,
host undo or persistence promise. No geometry admission by span count.
Curved stock and rational through loops require separate enclosure, support
and full-span quality proofs before they can use this entry point. No blind
pocket or partially trimmed source wall. A failed search emits no body and
does not invalidate the original sketch.

## Controls

`cargo test --profile iter --locked --offline --test section_bridges`:
two physical wall pairs including a more distant one, 50 seeded pairs
and copies, disjoint groups, truncated search and atomic refusals. Use
`python3 scripts/experiments/section_census/bridge_oracle.py target/iter/examples/section_census`
for the direct-product comparison after building the adapter. Keep the
[two exposed losses](../blockers/2026-12-23-guarded-spokes.md) visible.

## Convex host cuts

**Capability / follow-up.** In the same explicit polygonal call, after the
complete guarded baseline and bridges, visit the old convex host and optional
ring proposals on through removals. Do not visit blind, additive or guided
arrangements, synthesize void caps, strip operations or build the old radial
graph. Extract only sides used twice in opposite directions from each tiling.
Reject collapsed, same-direction or repeated uses. Install their endpoints
on the **original** contours and submit the lines to the same L1 closure.
An unpaired side defines neither a cut nor a new physical wall. A proposed
tiling is not evidence of material or regularity. Retain the same D8 tests,
actual tensor insertions, exact certificates, tie order, atomic refusal and
no solver admission. No new tolerance. `Host` denotes a containing polygon,
not execution by a CAD host. It is not a second closure or a guarantee of
feature support. Do not persist a variant number as a realization.

At `5c13cf4e`, `cargo test --profile iter --locked --offline` with
`--test regular_sections --test section_search --test section_refinement
--test section_bridges` passed 25 active tests (one ignored), including 50
seeded pairs with copies and both guarded recoveries in three placements.
The frozen **development** inputs of `section_census/build.py` through
`section_census P3` gave 425 A, 75 B, no C or miss; 67 winners from host
cuts. 5,039 logical parents, 5,183 initial and 5,236 final spans (count
parents from `body.parents`, not the first span field). The two extra
witnesses are excluded. Independently checked span counts, angular and
physical ceilings on all 502 bodies with `section_census/measure.py`.
The initial graph-based review patch gave 5,032 parents and 5,260 final
spans. Only `skew-22` changed body: 8 parents and 20→40 spans became 15
parents and 16→16 spans; the volume ceiling fell from 45 to 15 while the
angular ceiling rose from 4 to 11. Both are B. No cost or held-out claim.
