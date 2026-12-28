# Whole-wall bridge proposals (P3)

**Capability, explicit comparison only.** `section_patches::search::plan_with_bridges`
uses the [P2 intake, support guards, search and order](section-search.md).
The polygonal path takes audited straight stock, possibly concave, and isolated polygonal through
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

No solver, mechanical result, release claim, guaranteed downstream
treatment or host undo. No geometry admission by span count. No blind
pocket or partially trimmed source wall. A failed search emits no body and
does not invalidate the original sketch.

## Curved outlines and through openings

Only the explicit bridge search admits separated rational contours.
Use the audited positive-weight spans and a rational intrinsic frame.
Endpoint coordinates fix the search lattice. The weights and off-curve
controls remain rational. Smooth curved stock needs no vertex reserve.
Refuse curved stock with genuine corners, uncertain separation between
a curved span hull and a stock support, or an unrepresentable frame.

Use the original layouts, admissible slides and, on straight stock,
whole-wall proposals from endpoint chords. Restore every source curve
before closure. Do not split a curve on the authority of a chord. Exact
source-parameter subdivisions from the original ray layouts are retained. Require a cut to leave its incident control cone
or to be strictly separated from the entire closed hull of each
nonincident curved span. The homotopy to the chord cannot cross the
open cut, so the inside test using its midpoint is justified. Check
the connected arrangement and certify the actual homogeneous charts
and refined body at physical height. The chord does not become a wall.
No extra tolerance or change to the default polygon planner.

See [locked replay](section-replay.md#curved-source-intervals).
Run `cargo test --locked --offline --test section_arcs` for circular
and elliptic contours, independent material checks, seeded placements,
similarity copies, rejected touching or nested curves and restart.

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

## Orthogonal wall extensions

**Capability / additional proposals only.** In the same opt-in search,
require straight walls parallel to one of the two intrinsic axes and at
least one reentrant corner of an opening. Test turns relative to the
signed area of the ring. Do not round a skew edge to the nearest axis.
For each axis independently, intersect the vertex levels with all material
boundaries. Consider only consecutive hits. Skip coincident edges and void
intervals, and keep only material intervals incident to a vertex. Thus a
wall extension stops at the next obstacle instead of cutting through an
unrelated corridor at the same coordinate. Install endpoints on the
original contours, preserving their source labels. Internal lines are not
selectable walls. Submit the two alternatives after existing proposals;
no product of both line sets, no rectangular-grid builder and no additional
closure. A score cannot admit a map: retain all L1, D8 (including its
existing orthogonal scope), physical and angular gates, same budget and
ordering, no new tolerance or fallback. Refuse inadmissible inputs and
exhausted searches without publishing a partial body. Solver deferred.

At `af6e7cdf`, `cargo test --profile iter --locked --offline --test
section_bridges -- strips::` passed three tests: 50 distinct seeded
sections with reentrant openings, transformed copies and cyclic shifts,
a two-opening regression, skew exclusion and atomic refusal on contact.
On the 20 exposed `ellholes` review examples (not held out), 18 A and
2 B, including nine recoveries and five C to A transitions. Extensions
won 16 times. All 20 matched across cyclic shifts and oblique similarities
(both native nets and search summaries). On the 11 previously accepted
inputs logical parents went from 80 to 87, spans from 175 to 172. Four of
the five C to A changes use more spans. Do not conflate this comparison
with the separate legacy footprint on all 20: 885 parents / 885 spans
versus 172 / 351 in the new search. No monotonicity or optimality claim.

## Reentrant and oblique openings in separate chambers

**Capability / opt-in, straight polygonal extrusions only.** An oblique
convex neighbor used to suppress all orthogonal extensions. When there
is at least one rectilinear reentrant opening and at least one skew
strictly convex opening, also try the existing P2 material separators,
one opening per chamber. Every other opening must meet one of these
predicates. The ordinary all-orthogonal proposal is unchanged.

- In a reentrant chamber extend from real opening corners, in one
  intrinsic direction at a time, stopping at the first boundary.
- Around a convex opening require a convex chamber. Reuse the optional
  ring walk. Collinear contacts on a separator do not require a spoke.
  Screen optional sites against the existing corner capacity and prefer
  walks without a predicted angular warning before minimizing ring size.
  The ordinary score can still propose cuts if no such walk exists.
- Keep only shared sides; split all contacts on the common separators.
  Submit two complete proposals, never a Cartesian product of local
  choices. L1 alone closes the original contours. Only its original
  walls have design identities. Exact D8 and P1 checks on the actual nets,
  storage, failure atomicity, search order and tolerances are unchanged.
  A local ranking is not a map certificate. No new recipe, replay tag,
  default, solver admission or held-out claim.

`cargo test --profile iter --locked --offline --test section_bridges --
mixed::` covers 50 seeded sections, motion and cyclic copies, contact,
skew exclusion, support refusal, STEP and locked axial replay. A separate
[review witness](../blockers/2026-12-23-contracting-section-view.md) separates
native validity from finite tensor closure. Neither a blocked proposal nor
a search budget stop proves that no guarded plan exists.

Development audit on the 20 exposed mixed drawings in the PR 319–325
review (`jobs.json` SHA-256 `5c60b66b51a53624ec6e47409d09f79b5257a1d4ebd27ed08d5a214e35d71da4`):

| Search | A | B | C | Refused |
|---|---:|---:|---:|---:|
| `b3ad5a50` | 9 | 3 | 0 | 8 |
| With mixed chambers | 14 | 5 | 0 | 1 |

Seven recoveries, including one B. Both extensions of `mixed-n10` fail
D8; no waiver. Eleven old results are byte-identical. On fresh search
`mixed-n4` keeps 16 parents, reduces 42 spans to 23, but goes from A to B
(angular ceiling 6 to 14). A and B have equal priority before span count.
All twelve previous files still reopen byte-identically.

The 19 new results total 268 parents and 593 spans. Each passed independent
material and map checks on the original and a rational similarity. Each
original also passed create, reopen, +1 mm height, reopen and exact return.
OCCT read back 38/38 design views and 36/38 conforming views (same
contracting cycle in one original and its copy). Four additional non-reserved
drawings and their copies all gave B, including a convex pentagon beside
two recesses. No extrapolation to other families or the reserved set.
