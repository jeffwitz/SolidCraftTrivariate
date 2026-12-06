# Few-patch sections without triangulation (measurement)

Kind: Capability (planning). Owner rule of 2026-12-05: **no triangulation**
in the section planner; each contour is carried by very few B-spline
patches with ad hoc knot insertion (historically 4 per hole, as for quad
meshing; 2 may suffice for NURBS). Partition size is a problem: it drives
fillet capacity, STEP size, Wasm time and display fragmentation.

## Current state

General `sketch_layers_v2` sections go through the polygon planner. As soon
as a contour is not orthogonal it triangulates and splits each triangle into
three quads; curved holes become offset polygons plus a collar of blocks.
L profile alone: 2 blocks; with one small spline hole: 70. gen20: 165
blocks before P3, 205 after (the P3 corner supports were built on the
triangulated path). The four-map logic exists only for specific families
(rectangle with bore, octagon strips: `docs/architecture.md`,
`docs/sketch-nurbs-partition.md`).

## Measurement

`docs/plans/few-patches/few_patches.py` (Python, shapely; diagnostic, not a
certificate): straight cuts from each hole (2 or 4) to the nearest
boundary, one cut per reentrant outline corner, regions of the arrangement,
each mapped from a square by a Coons patch whose sides follow the region
boundary (curves stay curves, intermediate corners are C0 points), Jacobian
sign sampled on a 64 x 64 grid. Pocket bodies count both layers.

```sh
python3 -m venv V && V/bin/pip install shapely numpy
V/bin/python -I docs/plans/few-patches/few_patches.py CORPUS_DIR SIZES_DIR
MERGE=1 V/bin/python -I docs/plans/few-patches/few_patches.py CORPUS_DIR SIZES_DIR
```

(`CORPUS_DIR`: recipes written by `dump_prepared_operands`; `SIZES_DIR`:
models built by `solidcraft-trivariate build`.)

| Body | Current blocks | 2 per hole (Coons failures) | 4 per hole (failures) | 4, then merged while valid (failures) |
|---|---|---|---|---|
| gen00-gen05 (no hole) | 1-4 | 1-3 (0) | 1-3 (0) | 1-2 (0) |
| gen06 | 132 | 4 (4) | 10 (0) | 10 (0) |
| gen07 | 48 | 2 (2) | 4 (0) | 4 (0) |
| gen08 | 5 | 2 (2) | 4 (0) | 4 (0) |
| gen09 | 5 | 3 (1) | 5 (0) | 5 (0) |
| gen10 | 19 | 9 (2) | 15 (0) | 15 (0) |
| gen11 | 204 | 9 (5) | 15 (0) | 15 (0) |
| gen12 | 135 | 2 (2) | 6 (0) | 5 (0) |
| gen13 | 358 | 6 (4) | 16 (2) | 16 (2) |
| gen14 | 62 | 3 (2) | 7 (1) | 6 (1) |
| gen15 | 104 | 4 (2) | 8 (0) | 6 (0) |
| gen16 | 96 | 5 (3) | 9 (0) | 8 (0) |
| gen17 | 110 | 5 (3) | 9 (0) | 7 (0) |
| gen18 | 180 | 2 (2) | 8 (0) | 7 (0) |
| gen19 | 187 | 4 (2) | 10 (0) | 8 (0) |
| gen20 | 205 | 3 (2) | 9 (1) | 7 (1) |
| gen21 | 208 | 4 (2) | 10 (0) | 7 (0) |
| gen22 | 184 | 6 (3) | 12 (0) | 9 (0) |
| gen23 | 172 | 6 (4) | 12 (0) | 10 (0) |

## Reading

- Without triangulation the corpus needs 1 to 16 patches instead of 1 to
  358 blocks: one to two orders of magnitude fewer.
- 2 per hole is the most compact but a plain Coons map folds in about half
  of the cases (half rings meeting the plate corners mid-edge are strongly
  distorted). 4 per hole is almost always valid with a plain Coons map.
- Starting from 4 and merging neighbours while the merged Coons map stays
  valid keeps the robustness of 4 and recovers part of the compactness of
  2 (gen21: 10 to 7).
- Remaining failures (gen13, gen14, gen20: 1-2 patches each) need a better
  cut direction or a better map than arc-length Coons (both are splines; no
  triangulation needed).

## Construction (approved by the owner on 2026-12-05)

4 cuts per hole, one cut per reentrant outline corner, merge adjacent
patches while the merged map is certified, exact multi-span B-spline sides
(curves kept exactly, corners as C0 knots), fold creases and contacts as
inserted knots. The polygon planner's triangulated path and the P3 corner
supports would be retired from this route.

## Phase 1 result (kernel, `src/section_patches/`)

Approved and implemented: no triangulation. Cuts along `+x, -x, +y, -y`
from the extreme piece endpoint of every hole or pocket contour (a side is
skipped when a cut already arrives there; a cut may end on an earlier cut,
which is split exactly), one cut per reentrant outline corner. Faces of the
arrangement become one patch per z layer: four sides made of the exact
pieces (curves exact, intermediate corners C0, dyadic breakpoints), a
homogeneous rational Coons map cell by cell (unit end weights by an exact
linear factor), extrusion, and `certify_spatial` on every cell. The corner
set is the first of the candidate quadruples (largest left turns) whose
patch certifies. Selection (anchors, hits, face order, corners) uses
floating samples; geometry is exact.

Update (merge, tangency and anchors): adjacent faces sharing one cut and
the same material layers are merged while the merged patch certifies
(uncertified faces first); a floating Jacobian sample rejects hopeless
candidates before the exact certificate. A cut meeting a curve almost
tangentially is refused (another tied anchor is tried, otherwise the
direction is left out); a joined anchor is never reused; both turning
orders of the cuts around holes are tried. Faces must be simply connected.

| Body | Patches | Bézier cells | Certificate |
|---|---|---|---|
| gen00-gen05 | 1-2 | 1-5 | all cells |
| gen07, gen08, gen09 | 2 | 12-20 | all cells |
| gen12, gen14-gen18, gen20 | 4-6 | 20-40 | all cells |
| gen21-gen23 | 6-8 | 34-36 | all cells |
| gen06, gen10, gen11, gen13 (pocket, 2 layers) | 7-11 | 34-79 | all cells |

All 24 corpus bodies: 1-11 patches, every cell certified (the triangulated
planner used 1-358 blocks). The full corpus plans in about 85 s (iter
profile).

Tests: `tests/section_patches.rs` (corpus bounds and certificates,
invariance under translation, quarter turns and rescaling; diagnostic
`print_corpus_section_patches`).

## Next phases

1. Done: indeterminate patches, merging. Open: exact cut validity (no
   crossing) and global coverage certificate (today: by construction,
   selection in floating); planning time.
2. Done (`section_patches::native_body`, `src/section_patches/native.rs`):
   one parent per patch and layer (cells elevated to the patch degrees,
   C0 knots at the breaks, one integer gauge), interfaces for cuts and for
   contours with material on both sides, design regions with the source
   lineage (`lateral`, `through_wall`, `pocket_wall`, `cap_start`,
   `cap_end`, `pocket_floor`), layer interfaces. All 24 corpus bodies
   validate (exact traces, complete coverage) with 1-11 parents. Open:
   `source_domain` of curved walls, embedded vertical edges (at the C0
   knots of the outline and hole corners).
   STEP: the conforming view of native bodies propagates knots across
   interfaces; around a hole the patches parameterize a shared cut
   differently, so the propagation never closes (`view parameter overflow`
   on gen17, gen19). `NurbsBody::export_step_split_edges` exports instead
   one face per Bézier cell of each design region's own parent and splits
   a cell side at T junctions on straight sides (`nurbs_body/split_shell`).
   All 24 bodies export a closed shell, 13-364 KB (legacy 13 KB-1.16 MB);
   SolidCraft measures one closed body with the same volume as the legacy
   STEP for all 24 (difference below 1e-4 mm3). One B-spline face per
   parent side would shrink small parts further (phase 4).
3. Route `interchange::build` and the plugin to this builder; edge
   treatments on these parents (folds are knots: capacity from geometry).
4. Retire the triangulated path and the P3 corner supports from the route.

## Ring planner (owner model of 2026-12-05, conforming)

Owner model: at most four patches per face around its hole, through the
contour corners; each patch side is a single 1D spline with C0 knots at
contour vertices (embedded edges kept for fillets and chamfers); the rest
is parametrized inside the patches. Implementation (`cuts::ring_cuts`,
`conforming.rs`, `planned_rings`, `native_body_rings`):

1. Reentrant outline corners get a cut prolonging their incoming edge.
2. Holes are separated by axis lines placed in the widest gaps of their
   extents (k-d recursion); every face then holds at most one hole.
3. Every face with a hole gets a ring of four cuts. Variants tried in a
   fixed order, the first with every patch certified is kept: from four
   face corners spread around the hole (largest smallest angular gap), then
   also allowing cut junctions as corners, then cast outward from four hole
   points. A cut may end at a hole vertex only inside the cone of the
   prolonged hole edges (no reflex angle in a ring patch); at a smooth joint
   any transversal cut is admitted (no new split of the hole curve).
4. Conformity: every arrangement part gets a positive integer length shared
   by its two faces, opposite patch sides balanced to equal totals (gap
   spread proportionally over boundary parts); knots are integer positions
   over the totals, transported across interfaces by shifts or reflections,
   so both sides of every interface carry the same knots (finite closure).
   One degree for every parent.

Result on the 24 corpus bodies: 24/24 conforming native bodies, every cell
certified exactly, closed split-edge STEP 13-416 KB, SolidCraft measures one
closed body with the legacy volume for all 24. Parents 1-25, controls
8-1690. Tests: `every_corpus_body_has_a_conforming_ring_body`,
`ring_plans_follow_rigid_motions_and_rescaling`.

Default: `native_body` and `plan` use the ring planner; the merged
non-conforming plan stays as `plan_merged` for comparison only.

### Cost of bodies around circular holes

The corpus circle is exact and compact (four rational quadratic quarters,
nine controls). The earlier counts (570-1690 controls) came from the
construction of the volumes around it, not from the circle. Measured on
gen12 (one parent per patch and layer):

| Stage | Contour arc degree | Cell degrees | Controls |
|---|---|---|---|
| Before (`6e53221`) | 3 (gauge closure by a linear factor) | up to 4 (unit end weights by a second linear factor) | 600 (degree 4 imposed on every parent) |
| Degree harmonized per interface class only | 3 | up to 4 | 192 |
| Common polynomial factor of the homogeneous components removed exactly; corner gauge closed by constant scales plus at most one linear factor on the side where it costs least | 2 | 2 | 124 |
| Integer balancing with exact shares, exact covariant hole separation | 2 | 2 | 108 |

Corpus after these changes: controls 8-334 (circle parts 108-334, was
570-1690); split STEP 13-249 KB; 24/24 conforming and certified. The
original circle parameters (0, 1, 3, 7, 10) play no role: the conforming
layout replaces them by integer positions over the side totals.

Remaining sources: knot lines carried across interfaces by the conforming
closure (every part boundary becomes a knot of the facing patch), and the
four-arc joints of each circle that remain C0 knots of the patch sides.

Open: the legacy conforming-view export refuses some nets (the split-edge
export is used); vertical edge treatments (option B) on ring bodies (sweep
below).

### Vertical edge treatments on ring bodies (option B sweep)

`print_corpus_vertex_treatments`: every eligible corner of the 24 bodies,
fillet 0.5, chamfers (0.5, 0.5) and (0.5, 1), one treatment per run from
the original recipe, re-planned by the ring planner. This covers single
treatments only (not successive treatments, replacement or plugin replay),
and a refusal is not by itself proof that the treatment is feasible.

| State | Built | Refusals |
|---|---|---|
| `6e53221` | 634/684 | overflow 4, non-simple 20, quantization 4, reentrant 4, ring cut 2, uncertified 16 |
| `80c6925` (compact bodies) | 641/684 | non-simple 20, uncertified 15, reentrant 4, ring cut 3, separation 1 |
| Rules 1-4 (`089b578`) | 671/684 | uncertified 8, ring cut misses hole 4, separation 1 |
| Rules 5-7 (`a53d14b`) | 682/684 | uncertified 2 (gen23) |
| Rule 8, common conditions | 684/684 | none |

Rules (general, from the face cycles of the refused cases):

1. A reentrant corner is cut along one of its two edges (incoming edge
   prolonged, or outgoing edge prolonged backwards): the first option that
   ends on the outline or a cut, not on a hole. A cut from the outline to a
   hole made a face running along that cut twice (the refusal "face not
   simply connected": a chamfer of a reentrant corner leaves two 225 degree
   corners, the diagonal one aimed at the hole).
2. A reentrant corner already reached by a cut inside the cone of its
   prolonged edges (both angles at most pi) gets no cut of its own.
3. A concave curved piece of the outline is a rounded reentrant corner: cut
   from its end along its start tangent, or from its start along its
   reversed end tangent (a fillet radius r moves the sharp-corner cut by r).
4. A convex curved piece of the outline is a rounded convex corner: split at
   its exact middle; corner turns are measured on chords, so that middle
   keeps the turn of the corner (losing it made opposite-side balancing
   inconsistent: a part forced to zero length).

5. Rounded corners of holes (a curved piece between two straight pieces,
   or a treated corner profile by explicit lineage, since a chamfer is
   straight) are split at their exact middle. The middle is the ring cut
   target, admissible in the cone of the two adjacent straight edges (the
   cone of the sharp corner); the contact points are never ring targets.
6. A ring corner must see its hole: a small step from it towards the hole
   centre stays inside its face.
7. The ring variants are tried again with the other cut option of concave
   outline arcs first (it moves the radius step of a reentrant fillet from
   the ring patch to its neighbour).

8. A cut that meets an earlier cut exactly at one of its ends stops on
   that node (it was refused before: the gen23 separation line through a
   cut junction). With it the two gen23 fillets build; the bridge option
   (A in the blocker note) was implemented, never used by the sweep, and
   removed.

Common conditions of every ring variant (not preferences): contact points
of rounded corners are never ring cut ends (inward and outward rings); a
ring corner sees its hole from inside its face, also in the fallback (else
the variant is refused).

Treatment lineage is an explicit record on the profile entity
(`corner_treatment: {between, operation}`), read by the parser; an entity
id is never interpreted.

Tests: `treated_corners_give_conforming_ring_bodies` (11 cases, moved and
rescaled), `treatment_histories_replay_replace_undo_and_reopen` (edit
chain, below). Corpus without treatment unchanged: 24/24, 8-334 controls.

### Edit chain (`SectionHistory`)

Base recipe plus ordered treatments named by the persistent ids of their
two edges; every state is replayed from the base; push, replace (replays
later treatments), remove; a refused edit leaves the history unchanged;
`to_json`/`from_json` for save and reopen. Covered by the scenario test:
fillet, chamfer on the adjacent corner (shared edge), replacement of the
first, refused oversize edit, undo and redo by states, save, reopen, more
edits, split-edge STEP.

Control weights: `remove_common_factor` keeps the original net when the
reduced net has a nonpositive control weight (a positive denominator can
have nonpositive Bernstein coefficients at the lower degree; regression
`a_reduction_with_a_nonpositive_weight_keeps_the_original_net`).
