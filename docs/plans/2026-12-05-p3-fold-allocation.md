# P3: fold allocation, implementation and validation history

Kind: Capability. Initial base: `main` at `9de76df` (code at `4c37dd3`).
Status: **planner corner supports and reception fixes integrated in `main`
through `8d1e0bf`.** The public regression on `f0c45e5` accepts all four
operations at 1/2, 1 and 2 mm on both acute gen20 vertices. The full sweep
of the earlier planner-supports revision `0a3f30c` has no violation;
T2 passes on `f0c45e5`. Section 7 records the scope of each result. The
fold prolongation remains a fallback. No backward compatibility is kept
(owner decision of 2026-12-05).

Sections 1-6 retain the initial diagnosis, proposal and intermediate
prolongation results. They are historical stages, superseded for the two
gen20 corners by section 7. The active specification is
[planner corner supports](../capabilities/planner-corner-supports.md);
the [resumption guide](2026-12-04-hard-problems-handoff.md) records current
work and validation.

## 1. Reference state

Full generality sweep at `4c37dd3` (24 bodies, release, about 20 min): no
certificate refusal, no arithmetic overflow; six obligations fail, all on
the two convex outline edges of gen20 named below. Release checks at
`4c37dd3`: library `exact::` 31 and `embedded_edge` 16 pass,
`tests/nurbs_fold_edit.rs` 7, `embedded_edge_operations` 13 (1 ignored),
`make check-integration` passes (resumption guide, section 6).

## 2. Initial diagnosis of the two gen20 edges

gen20 is the hexagon `[16,0] [52,0] [68,12] [52,24] [16,24] [0,12]` (unit
1 mm, height 8 mm). Its through holes are the square `[12,18] × [9,15]`
and the two circles centred at `(29,12)` and `(43,12)`, each of radius
3 mm. These values follow from `spec(20, SEED)`, `outline` and
`hole_operation` in `tests/references/edge_generality_corpus.rs`. The two
edges are the vertical edges at the **acute vertices** `(68, 12)`
(`gen20-outline-1`/`gen20-outline-2`) and `(0, 12)`
(`gen20-outline-4`/`gen20-outline-5`); interior angle `2 atan(3/4) ≈ 73.7°`.

| Quantity | Vertex (68, 12) | Vertex (0, 12) |
|---|---|---|
| Preparation route | collar over a three-cell source fan | collar over a three-cell source fan |
| Source fan, boundary side of the first cell | `(0,0)`–`(-7/96, 7/128)`: 35/384 ≈ 0.091 mm | `(0,0)`–`(7/96, 7/128)`: 0.091 mm |
| Allocated fold, outer rails (exact) | 35/1536 ≈ 0.0228 mm and 5/2 mm | 35/1536 ≈ 0.0228 mm and 5/2 mm |
| Collar scale on the short rail | 1/4 of the first cell side | 1/4 |
| Straight design face beyond the vertex | 20 mm (to `(52, 24)` / `(16, 0)`) | 20 mm |
| Certified at `unit/64` = 1/64 mm | chamfer (s, s) and the orientation with 2s on the long rail accepted; fillet and chamfer (s, 2s) refused, `SizeExceedsLocalLimit` | chamfer (s, s) and (s, 2s) accepted; fillet and chamfer (2s, s) refused, `SizeExceedsLocalLimit` |

The table records measurements of the initial state. The diagnostics below
inspect the current checkout and do not reproduce that historical partition;
some were added during P3. Exact sections:
`EDGE_TIMING_CASE=20 cargo test --profile iter --test
edge_generality_sweep print_exact_fold_sections -- --ignored --nocapture`;
source fans: `print_source_fan_at_vertex` with `EDGE_VERTEX=68,12` or
`0,12`.

**Why the original fold was small.** The source partition contained sliver
cells along the horizontal line `y = 12`, ending at both acute vertices.
The initial reading attributed them to a guide through the hole centres;
inspection of the planner later identified two nearly coincident automatic
bridges (section 7). Near each vertex, each sliver met the outline over only
35/384 ≈ 0.091 mm (`face136`, then `face139`, … at `(68, 12)`; `face1`,
`face3`, … at `(0, 12)`), while extending several millimetres inward.

The fold's outer rails lie on the material-boundary rays `E–R0` and
`E–Rq` of the source fan, and stop at the first planner junction `R0` on
the outline. The collar then takes a fraction of `|E R0|`. **The rule that
produces the small fold is that the allocation is measured on the planner
partition (the first junction on the boundary ray), although `R0` is not a
design vertex: the outline continues straight for 20 mm.** The capacity
limit is the support, not the geometry.

**What limits the treatments.** At this vertex the fillet contacts lie at
`r / tan(θ/2) = 4r/3` from the corner: 0.0208 mm for `r = 1/64`, just
inside the 0.0228 mm rail; the fillet is refused with
`SizeExceedsLocalLimit` (contact, tail-monotonicity or contact-triangle
limits of `nurbs_fold_edit`; the exact sub-reason was not isolated). A
chamfer with 2s = 1/32 mm on the short rail exceeds it. Refusal class (CdC table): **limit of the
prepared support**, not a physical obstacle.

**Source-geometry distances.** Both incident outline segments are 20 mm
long. From `(0,12)`, the nearest hole is the square, whose left side is
12 mm away; from `(68,12)`, the nearest hole is the circle centred at
`(43,12)`, whose boundary is 22 mm away. The earlier reference to a circle
at `(25,12)` was incorrect. These distances explain why the first planner
junction is not a physical obstacle. They do not certify a three-dimensional
treatment support or a maximum operation size.

## 3. Historical proposal: extend the fold along straight boundary rays

This proposal preceded the prolongation implementation in section 5 and
the planner-supports decision in section 7.

1. **Clearance along a boundary ray.** For each boundary ray `E–R0` of a
   fan, if `R0` lies strictly inside a straight design face (collinear with
   `E` and with the next boundary vertex `P` of the neighbouring cell `N`
   across the edge `R0–S0`), the ray can be prolonged to `P`. The proposed
   boundary-ray reach is `d = |E P|` (repeatable cell by cell up
   to the end of the straight face or an obstacle; a first version stops at
   one neighbour).
2. **Allocation.** The free-collar construction already accepts an
   arbitrary outer chain and certifies the union: the fold cells become
   `[E, A, A+Y, Y]`, `[E, Y, Y+B, B]` with `A = E + λ (P - E)`, `λ = c, c/2,
   ..` (`c` the collar clearance fraction), the source region is the fan
   plus `N`, and `R0` disappears from the straight boundary. `N` and its
   axial column are rebuilt with the fan; its other sides stay exact. `N`
   must not belong to another prepared fan (protected cells refuse the
   extension, which then falls back to the current route).
3. **Trigger.** A geometric, scale-invariant predicate: extend a side when
   its rail is below a fixed fraction (for example 1/4) of the prolonged
   clearance `|E P|`. No coordinate, size or name from gen20.
4. **Proof.** Unchanged template certificate on the union (strict corner
   determinants, exact oriented boundary, simple boundary, area), plus the
   existing parent certificates. The fold scale and the clearance are
   reported per edge.

The proposal expected rails of about `λ |E P|`, with `|E P| ≥ 0.18 mm`
after one neighbour and larger with more, sufficient for all four
operations at `unit/64`. Section 6 records the measured outcome and the
limits that led to the planner-supports decision.

## 4. Compatibility

The owner decided on 2026-12-05 that no backward compatibility is kept
during development (`docs/decisions/2026-12-05-no-backward-compatibility.md`).
The prolongation changes the preparation of affected bodies directly.
During that intermediate stage, the stored reference operand
`docs/cad/embedded-edge-operations/final.native.json` still replayed because
its body did not trigger prolongation. This is a historical observation;
the current-code replay audit remains required for regenerated fixtures.

## 5. Fold-prolongation implementation, now a fallback

- `embedded_edge_prepare/extension.rs`: starting from the corner fan, a
  boundary ray ending at a junction of the planner (the outline continues
  straight) is prolonged by the cells that meet there, while it is shorter
  than a quarter of the opposite ray, up to 8 junctions per ray. Steps are
  refused if a new cell is in another layer, protected, or carries another
  design-edge corner.
- `embedded_edge_templates::prepare_extended_collar`: boundary of the
  conforming union, removal of the junctions on the two straight rays,
  dividing directions (the sum of the rays first), then the free collar on
  the region (`free_collar::prepare_region`); unchanged template
  certificate on the union.
- Planner: tried before the inherited, T1 and collar routes (not for the
  four-corner T2 cell); any obstruction keeps the previous route.
  `PreparationReport::extended_collar_templates` counts it.

## 6. Historical prolongation results at `37d91d8`

Full sweep (24 bodies, iter profile, 21 min): all bodies prepare; acceptance
vertical convex outline 77.8 % (77.0 % before), reentrant hole 55.0 %
(54.6 %), reentrant outline 61.2 % (57.2 %). Violations: **1** (6 before).
Module tests: library `embedded_edge` 16, templates 5, preparation 8,
`nurbs_fold_edit` 7, T2: pass.

| gen20 vertex | Fold rails before | Fold rails after | Accepted sizes |
|---|---|---|---|
| (0, 12) | 0.023 and 2.5 mm | 2.52 and 2.5 mm | every tested operation through 3/4 mm; symmetric chamfer at 2 mm; fillet 1 mm `CertificateNegative` |
| (68, 12) | 0.023 and 2.5 mm | 0.158 and 0.156 mm | every tested operation through 1/16 mm only |

(`print_vertical_edge_outcomes`, sizes 1/64 to 2 mm.)

**Problem 1: sliver cells on the vertex bisector (planner).** The line
`y = 12` carrying the sliver cells (about 0.07 mm thick, 7.5 mm long) is
exactly the bisector of both acute vertices. A fillet fold is naturally
symmetric about the bisector, but the sliver vertices lie on it, and the
free collar adds no new points: every quadrangulation of the transition
region fails above a small fold scale (traced per scale and direction). At
(68, 12) the best certified fold is 0.156 mm. At (0, 12) the collar finds a
2.5 mm fold only with a dividing direction 14° off the bisector.

**Problem 2: fillet on an asymmetric fold.** That off-bisector fold at
(0, 12) refuses a 1 mm fillet with `CertificateNegative` (both knot
policies), while chamfers pass to 2 mm.

**Options considered before the planner decision.**

- Planner: reorganise automatic construction lines and reserve the corner
  supports before partitioning. This option was selected and is implemented
  in section 7; physical contours remain exact.
- Preparation: locally remesh the vertex neighbourhood, absorbing slivers
  and their neighbours with interior Steiner points and a certified convex
  quadrangulation. This larger option was not selected for P3.

The recorded measurements above belong to `37d91d8`. The diagnostic below
inspects the current checkout, so its current output reflects the
planner-supports construction:
`EDGE_FILTER=outline EDGE_TIMING_CASE=20 cargo test --profile
iter --test edge_generality_sweep print_vertical_edge_outcomes -- --ignored
--nocapture`.

## 7. Planner decision: reserve corner supports before partitioning

Owner decision (2026-12-05): the planner builds the supports needed by edge
treatments before partitioning the rest; automatic construction lines may
be reorganised and auxiliary rational points are allowed; treatment
capacity is an admissibility condition before the block count.

**Exact cause of the slivers.** The triangulated planner path adds a full
width horizontal bridge at the mid-level of every contour
(`sketch_layers::graph`). The polygonal contour of one circular hole of
gen20 has its mid-level at 12.109 mm, the outline and the other holes at
12 mm: two nearly coincident bridges cut the sliver cells.

**Implementation** (`src/sketch_corner_supports.rs`, `src/sketch_layers.rs`):

1. Support at each convex outline corner `O`: triangle `[O, A, B]` with `A`,
   `B` on the incident edges at the largest dyadic fraction (at most 1/2)
   of each edge whose points lie on the doubled planner grid, and the
   interior segment `O-M` to the chord midpoint. Exact checks: inside the
   material, no contact with other contours or supports, no automatic
   bridge across its interior except along `O-M`, explicit guides not
   crossed. Most acute corners are served first. In the triangulated path
   each half becomes three quads, so exactly two cells meet at `O`, with
   rails `|OA|/2` and `|OB|/2` (an inherited fold, no collar).
2. Bridges of the supported path: a contour gets its mid-level bridge only
   if no bridge already chosen crosses its vertical extent.
3. Capacity, as an improvement with fallback: if the selected candidate
   has a junction on an incident edge closer to `O` than a quarter of
   `|OA|` (half of the support rail), the triangulated candidate with
   supports replaces it when it is admissible itself (`partition` and
   `partition_nurbs_aware`). If that candidate fails, the previous one is
   kept: this improves the capacity when the construction succeeds; it is
   not yet a guarantee of a minimum treatment size. The test is exact
   (linear comparison `4 dot >= |d|^2 w` in arbitrary precision; the first
   version squared i128 products and could overflow, see the review of
   `0a3f30c` and `capacity_is_exact_for_large_homogeneous_weights`).
4. Orthogonal sections and forced triangulation are unchanged.

**Results.** gen20, both acute vertices: fillet and the three chamfer
families accepted at every tested size from 1/64 to 2 mm (diagnostic
`print_vertical_edge_outcomes`), and asserted through the public entry at
1/2, 1 and 2 mm (24 transactions), including the former 1 mm fillet
refusal and the (2, 4) and (4, 2) mm chamfers. These are discrete tested
sizes; they do not prove acceptance at every intervening size.

**Validation.** Intermediate version (lattice multiples, before dyadic
fractions and acute-first order): full sweep of 24 bodies without
violation; acceptance vertical convex outline 78.5 %, reentrant hole
55.3 %, reentrant outline 61.2 %. Planner-supports revision `0a3f30c`:
library `sketch`
38, `embedded_edge` 16, preparation 8, fold 7, templates 5,
`embedded_edge_operations` 13 (1 ignored) and T2 pass; full sweep (24
bodies, 25 min): no violation, acceptance 78.4 / 55.7 / 61.2 %.
The reception fixes use an exact capacity predicate and extend the public
test. At `f0c45e5`, six support unit tests, the public regression at
1/2, 1 and 2 mm (204 s), and T2 pass. These fixes are integrated in `main`
through `8d1e0bf`; the full-sweep result remains attached to `0a3f30c`.

**Tests.** `sketch_corner_supports` unit tests cover symmetric supports
clear of holes, orthogonal and forced cases, a nearby hole and exact
capacity with large homogeneous weights.
`supports_follow_uniform_scaling_on_representable_grid` compares scales
32 and 64; `acute_corners_keep_supports_after_a_quarter_turn` checks
support existence at the rotated acute corners.
`acute_outline_vertices_keep_nontrivial_prepared_rails` checks the two
prepared corners' rail lengths, without asserting use of prolongation.
`acute_vertices_accept_usual_sizes_through_the_public_entry` checks all
four operations at 1/2, 1 and 2 mm on both vertices and preserves parent
identities. Replacement equality and exact replay are checked on the first
vertex at 2 mm.

**Limits.**

- The scaling condition is unchanged representability of every fractional
  candidate on the doubled planner grid before and after scaling, not just
  of the selected candidate. The regression compares coordinates scaled by
  32 and 64. A coarser grid can select a smaller fraction. The quarter-turn
  test establishes support existence at the acute corners; unchanged
  capacity under rotation is not established.
- A full-width automatic bridge of a nearby contour can still cross a
  support and shrink or remove it (one-sided bridges or chosen levels would
  remove this).
- Only convex outline corners get supports; reentrant corners (holes,
  inner corners) still rely on the collar routes.
- The fold prolongation is no longer exercised by gen20; it keeps no
  dedicated regression.
