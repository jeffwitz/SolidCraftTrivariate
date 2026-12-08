# Capability: local through hole in an untreated parent (S4.1, first operator)

Kind: Capability. S4.1 (library): branch `claude/s4-through-cut`,
operator `section_patches::through_cut` (`src/section_patches/through_cut/`).
S4.2 (typed history, persistence, plugin route): branch
`claude/s42-typed-history`, section "S4.2" below.

## Admitted class

- Input: a native body (`NurbsBody`, read through the codec, no recipe, no
  planner) and a circle with rational centre and radius (exact on the
  quantized host input), cut through the whole body height.
- The closed disk lies inside the section of **one parent** that is a plain
  extrusion of one planar section on every `w` span (no earlier treatment
  moved its map), occupies the body's only layer (both cap faces are design
  regions, not interfaces) and carries no embedded edge.
- Containment is proven exactly, never sampled: an interior parameter of
  the parent maps into the open disk (exact evaluation), and every Bézier
  piece of the parent's four sides is strictly outside the closed disk
  (Bernstein sign of `(X - cx W)^2 + (Y - cy W)^2 - r^2 W^2` with binary
  subdivision: all coefficients positive proves the separation; a
  nonpositive end coefficient is an exact contact witness). This is the
  certified positive separation of owner decision D10: the circle is exact
  (no approximation band) and the parent's sides are its own exact maps.
- The parent's corners are seen from the centre in counterclockwise order,
  and each side is seen in one monotone sweep of directions
  (`through_cut_side_not_visible` otherwise).

## Construction (exact)

The parent is replaced by four ruled patches, one per side:

- the outer side of patch `k` is side `k` of the parent with the same
  parameter, controls and weights (exact degree elevation to at least 2
  only); the interfaces and design regions of that side move to patch `k`
  unchanged (same axis, side, domain and orientation);
- the inner side is an arc of the exact circle: one rational quadratic
  piece `(1, cos(a/2), 1)` per span of the outer side, split at directions
  of the side's joints (spans covering more than 120 degrees are halved
  exactly). Split points are circle points of doubled rational angles
  (rational half-angle vectors from Stern-Brocot quarter-angle tangents in
  disjoint intervals around the wanted directions), so every arc weight is
  rational, joints have weight 1 and the corner lines shared by
  neighbouring patches are identical. The circle is scaled by the parent's
  mean corner weight (uniform radial parametrization);
- radial degree 1; extrusion with the parent's own `w` degree, knots and
  heights.

New parents are named `<parent>.<contour>.s<k>`. New interfaces: the four
corner lines. New design regions: the hole wall (`feature/<contour>/wall`,
role `through_wall`, lineage `{operation_id, sketch_entity_id}`); the
parent's cap regions are copied to the four patches. So `edit_cap` treats
the new hole's edges like any contour.

## Certificates

- Planar Jacobian of every Bézier cell of the new patches, exactly
  (`jacobian::certify`), strictly positive on the closed cell.
- `NurbsBody::validate_structure` (exact interface comparison on common
  refinement and elevation, region coverage).
- Every parent other than the replaced one is returned byte-identical.

Tolerance: none (exact on the quantized input). Regularity mode: geometric
validity and a strict planar Jacobian certificate on every cell (no
singular set). Analysis admissibility: not qualified.

## Refusals (atomic)

`through_cut_radius`, `through_cut_centre_not_in_material`,
`through_cut_parent_treated` (see the isolation witness below),
`through_cut_parent_not_plain`, `through_cut_crosses_parent_boundary`,
`through_cut_clearance_inconclusive`, `through_cut_spans_layers`,
`through_cut_embedded_edge`, `through_cut_corners_not_around_hole`,
`through_cut_side_not_visible`, `through_cut_arc_split`,
`through_cut_cell_not_certified`, `through_cut_split_cap_region`,
`through_cut_parent_name_taken`, `through_cut_coefficients_exceed_storage`.

## Why the parent must be untreated (isolation witness)

`tests/s4_isolation_witness.rs`: on the real parents of a plate with a
spline hole and a square hole, after a native fillet of the spline hole's
top edge (radius 1 and 2), the edited map `F` and the original map `O` are
evaluated exactly at the centre of every Bézier cell. In every edited
parent, **every cell of the treatment span moves** (up to 0.43 mm at a cell
centre, including a parent that touches the treated contour only at a
corner node); every cell below the treatment span keeps the original map;
the square hole's parents are byte-identical. On a cell, `F - O` is a
rational map with positive denominators: non-zero at one point, its zero
set has empty interior, so **no knot insertion isolates a sub-box with the
original extrusion map inside an edited parent's treatment span**. The
displacement of `edit_cap` is a Coons extension of the contour data over
the whole parent section (linear blending to the opposite side), so its
parametric support is the whole section of every support parent, while the
physical change is limited to the fillet band. A through hole crosses the
treatment span, so a local cut needs a parent the treatment did not move.

## Tests

`tests/s4_through_cut.rs`:

- `through_cuts_after_a_fillet_replace_one_untouched_parent`: after a
  native fillet of the spline hole, a hole in each untouched parent; volume
  `pi r^2 h` (independent Gauss quadrature of the replaced and created
  parents; the others are asserted byte-identical); a native chamfer of the
  new hole edits only the new parents and removes the Pappus volume
  `2 pi (r + a/3) a^2 / 2`.
- `through_cuts_refuse_what_they_cannot_isolate`: circle crossing the
  parent boundary (radius 1.02 times the sampled clearance), centre in a
  parent moved by the fillet, centre in the spline hole; input unchanged.
- `generated_through_cuts_after_treatments` (24 cuts) and
  `generated_through_cuts_after_treatments_full` (ignored, T3: 72 cuts):
  seeded plates at scales 1/2, 1, 2, quarter turns and translations, a
  fillet or chamfer on either cap, random circles (position 0.25-0.75 of
  the parent parameters, radius 0.2-0.8 of the sampled clearance). Result
  of the full campaign: 72 cuts accepted, 0 refused, 72 volume oracles
  passed; 71 chamfers of the new holes pass their oracle, 1 is refused by
  the editor's explicit integer capacity (`native_cap_exceeds_native_integers`,
  radius 0.65 mm at scale 1/2, setback 1/32 mm), which the test admits only
  under that exact code.
- `through_cuts_follow_rigid_motions_and_rescaling`: the same quantized
  circle moved exactly with the plate (quarter turns, translations, scale 2)
  is accepted with the scaled volume; split-edge STEP export and the JSON
  round trip of the cut body.
- `replacing_the_fillet_replays_the_cut_and_its_chamfer`: fillet 1 then
  replaced by 2, cut and chamfer replayed from their semantic requests: the
  cut's parents and its chamfer are byte-identical across the replacement.

## S4.2: typed history, persistence and SolidCraft route

Decision: [typed native operations](../decisions/2026-12-07-typed-native-operations.md).

- `NativeOperation::{CapTreatment, ThroughCut}` in `NativeHistory`; a cut
  is recorded as `native_topology_edit`, `partition_change =
  local_replacement`, with its deleted and created parents; replay
  re-resolves the cut on each state (`push_operation`,
  `replace_operation`; `replace` of a cap edit replays later cuts).
- `NativeFeature::through_cut(ThroughCutRequest)`: the persisted request
  holds the exact quantized circle, the cap plane, `into_material`,
  `through_all`, the host sketch id and entity ids, and the semantic
  identity of the hole (`feature/<contour>/wall`); the new hole's cap edges
  resolve for `edit_cap` (pick resolver contours of cuts).
- Sidecar `native_feature_v1`, additive `kind` discriminant; S3 cap edits
  without `kind` are read unchanged (local read adaptation).
- Plugin: a cut (`extrude`, operation `cut`) whose sketch holds one circle
  on a top or bottom face of a native feature goes to
  `NativeFeature::through_cut`: the circle centre and radius come from the
  sketch and its plane frame, quantized to `QUANTUM`; the plane must be a
  cap plane within `HOST_MATCH`, the depth the whole height (blind cuts
  refused). The new revision is inserted as a new import after the sketch
  and the previous body removed (the host cannot edit an import that a
  sketch is attached to); no host Boolean. Report: `edit_engine =
  native_topology_edit`, `partition_change = local_replacement`,
  `deleted_parents`, `created_parents`.
- Tests: `tests/s4_typed_history.rs` (persist, reopen, replace the first
  fillet with the cut and chamfer replayed byte-identically, definition
  reproduces the body; atomic refusal when the replay cannot place the cut;
  S3 revisions read). Headless SolidCraft: `scripts/headless_plugin/s4.py`.

## D10: reported rebuild of a cut in a treated parent

Branch `claude/s4-d10-fallback`. When the local cut is refused for a
reason other than the circle itself (`through_cut_parent_treated`, a circle
crossing its parent's boundary, a local ring that cannot be built or
certified), `NativeHistory` asks the section path to rebuild the definition
with the cut as a recipe hole (`section_patches::cut_rebuild`), only after
the exact independence proof of the decision record
`2026-12-07-typed-native-operations.md` (cut disk at positive certified
distance from every earlier treatment band, setback plus `APPROX` for
approximated surfaces, and from every contour). Reported
`edit_engine = section_rebuild`, `partition_change = repartitioned`,
`fallback_reason` = the local refusal. The new hole keeps its design
feature, so a later chamfer resolves; the revision persists, reopens, and
its definition reproduces the body; replacing an earlier fillet replays the
rebuilt cut. The plugin reports the engine of the edit as recorded.

The circle of a rebuilt cut is written with symmetric weights
`(1, cos(a/2), 1)` at doubled Pythagorean angles (all joint weights 1): the
planner gauges every patch around its corners, and unequal joint weights
made its cap treatment refuse (`cap_treatment_weights_changed`).

Tests `tests/s4_cut_fallback.rs`: a cut in a fillet-moved parent rebuilt
with the disk volume (bound: two certified approximations of the same
fillet on different partitions), a chamfer of the new hole (Pappus), save,
reopen, definition audit, replacement of the fillet; near misses refused
atomically (`through_cut_meets_treatment` for a disk 1.05 mm from the
spline contour with radius 0.6 and fillet 1, `through_cut_meets_contour`
for a disk crossing the square hole); a seeded generator classifying
circles by sampled distances with a margin, counting every classified
attempt (83: 29 local, 13 rebuilt, 23 planner refusals, 18 interaction
refusals); planner capacity refusals are reported separately from
geometric refusals. Headless SolidCraft: `scripts/headless_plugin/s4_d10.py`.
The split-edge export of a chamfered rebuilt hole is now covered by the
active regression `rebuilt_hole_chamfer_exports_a_closed_split_edge_step`.
The exact sewing repair recognizes positive-weight, monotone rational
Bezier edges whose Euclidean controls are exactly collinear, uses an exact
degree-one boundary segment, and splits it at every exact foreign vertex.
This changes only the derived STEP boundary representation; parent controls,
knots, surfaces, regions and interfaces are unchanged. Curved edges retain
their spline representation. Collinear backtracking curves and storage
overflow are refused, not linearized. Tests in
`tests/step_rational_straight.rs` cover non-affine rational lines, two and
three foreign vertices, reversed traversal and face order, curved edges,
off-interface vertices and a true three-use non-manifold edge.

T3 export coverage: `tests/s4_nonstar_ring.rs` exports every accepted
generated cut and each accepted follow-on chamfer. The seeded campaign
accepted 66 cuts (53 in sub-boxes); all 66 cut exports and 53 chamfer exports
passed. Six cuts were refused by coefficient storage. Thirteen follow-on
chamfers retained their explicit fold, elevation or integer-capacity refusal.
The D10 SolidCraft acceptance, including STEP export and SolidCraft plus
FreeCAD/OCCT readback, is recorded in
[`S4 STEP sewing review`](../reviews/2026-12-08-s4-step-sewing/README.md).
The STEP writer's outer-loop orientation is specified in the
[native NURBS parent contract](native-nurbs-volumes.md#n3--audit-provenance-persistence-and-export-use-the-same-parent);
the D10 cut-and-chamfer regression also asserts that outer-bound orientation
is independent of each face's `same_sense`.

Also fixed in S4.1's locate: Newton from one seed per cell diverged on
strongly curved single-cell parents and refused a circle in the material
(`through_cut_centre_not_in_material`); it now uses a 5 x 5 seed grid per
cell, a damped step and an exact check of every iterate within half a
radius of the centre (selection only; the containment proof is unchanged).

## Open

Section-path capacity of D10 rebuilds (`section_patches_no_ring_plan`,
`cap_treatment_weights_changed` when a rebuilt patch carries a treated
contour and a planner-split circle side), local cuts in a parent moved by a
treatment (S4.3), cuts spanning several parents, several layers,
blind holes, non-circular profiles, the integer capacity of the stored
controls (i64) for small circles at small scales.

## Ring in a restricted sub-box

When a whole-parent ring fails its visibility or cell certificate, the
operator may restrict the parent to a parameter box around the disk.
The candidate must prove clearance, containment and cell orientation.
Surrounding pieces are exact restrictions and their parent IDs are listed
in `ThroughCutEdit::restricted`. If a compact treatment first required
slab isolation, the edit also records that split. Coefficients exceeding
storage can still cause refusal. See `tests/s4_nonstar_ring.rs` for the
seeded cut campaign and its separate follow-on chamfer counts.
