# Embedded cap treatments: problems, agreed strategy and work contract

Status: active work contract (2026-12-06). Read it with `AGENTS.md` and
`docs/STATUS.md`. It is written so that a new session with no conversation
history can resume the work. Kind of work: **capability** (AGENTS §1); no
claim protocol.

## 0. Where the work is

| Item | Value |
|---|---|
| Worktree | `/home/jeff/Code/SolidCraftTrivariate-claude-p3` |
| Branch | `claude/few-patch-sections` (pushed to origin; last commit `3653647`) |
| `main` | fast-forwarded to `778f3c3` on owner request; push to `main` only on explicit owner request |
| Owner checkout | `/home/jeff/Code/SolidCraftTrivariate` on `campagne-nurbs-multiboucles`: **never touch it** |
| Build | `CARGO_TARGET_DIR=$PWD/target`, profile `iter` for tests (`cargo test --profile iter --locked --offline ...`), `--release` for timings |
| Commits | English, kind in the message, `[skip ci]`, `Co-Authored-By` trailer |
| Reports to the owner | French; code, docs, identifiers and commits in English |
| SolidCraft test instance | `GUEST_MS=120000 scripts/launch_solidcraft_edges.sh [--no-build] [DOC.sc]` (port 47021). The launcher always opens a new instance; close the running one first (`kill $(pgrep -x solidcraft)`, never `pkill -f`, which kills the shell). Without a document it opens `build/solidcraft-edge-test/empty.sc`: copy owner documents to another name first. Owner test document: `build/solidcraft-edge-test/piece-spline-2026-12-06.sc` (rectangle outline + closed spline hole, extruded, fillet on the spline top) |
| Owner history fixture | the scratchpad copy `user-history.json` is not durable; regenerate it from the `.sc` (the STEP of the import embeds `section_history_v1`) or from `section_patches::section_recipe_from_spans` |

Owner rules that apply here (memory + AGENTS): no backward compatibility of
stored formats during development; no triangulation; at most four patches
per hole through the contour corners (ring planner); generality (no
fixture literals, invariance under rigid motions and scaling, seeded
generators, near-miss refusals); tolerances only from `src/tolerance.rs`
(`QUANTUM` 1 nm, `APPROX` 1 µm, `host_match`); stop rule with a
`docs/blockers/` note after two failed general approaches.

## 1. What "embedded" means (agreed with the owner and the reviewer)

An edge treatment (fillet or chamfer) is **embedded** when it is
represented inside the existing block complex instead of by rebuilding or
re-partitioning the body:

1. **Input is the native body** (`NurbsBody`, codec `native_nurbs_body_v1`),
   not the recipe. The edit does not call the planner.
2. **Locality.** Only the parents of the treatment support change. Every
   other parent is returned byte-identical (including earlier exact
   refinements). Interfaces between a changed and an unchanged parent are
   *protected* and must pass the exact interface comparator
   (`NurbsBody::validate_structure`, common refinement + cross products).
3. **Independence of treatments.** A treatment of one contour must not
   constrain, refuse or visibly mark another contour. Order of operations
   must not matter for admissibility when the supports are separate.
4. **Certification of the real 3D map.** Every new Bézier cell is certified
   by the exact 3D Jacobian certificate on its actual controls
   (`section_patches/jacobian3.rs`); zeros are admitted only on declared
   rails (fillet contact rail on the treated wall at the cap, vertical
   rails over flat section corners, decision D4). AGENTS §5: record
   geometric validity, map regularity (singular set) and analysis status
   separately.
5. **Design regions.** The treated wall region is split into wall and
   treatment surface (`cap_fillet` / `cap_chamfer` roles) with the contact
   rails recorded in metadata. No other region changes.
6. **Transaction.** A refusal leaves the input byte-identical.
7. **Host view.** Knots are a parametrization detail: they must never
   appear as edges in SolidCraft. Only design-region boundaries are host
   edges.

## 2. Current state (what exists and works)

### 2.1 Ring planner and history path (used by the plugin today)

- `section_patches::native_body` / `native_body_capped(recipe, caps)`
  (`native.rs`): ring planner, conforming integer parametrization, exact
  rational Coons patches, certified cells. 24/24 corpus bodies.
- `SectionHistory` (`history.rs`, JSON `section_history_v1`): base recipe +
  vertical-edge steps (`treat_vertex`) + cap treatments (`CapTreatment
  { contour, upper, operation }`). `body()` **rebuilds from the recipe**
  (planner included) and now caches the body of its exact state
  (`BuiltBody`, keyed by base, steps and caps).
- Cap construction in the history path: `caps.rs` (`Field`: exact unit
  normals of lines, concentric arcs, certified normal fit for splines via
  `offset_fit.rs`; mitered nodes, rounded miters at curve junctions;
  `split_curves_at_knots`; `moved_patch`) and `cap_parent.rs` (spans in the
  existing layer parents).
- **Mixed operations on one cap face** (commit `953b2a4`): the treatments of
  one cap side share one *height law* (`cap_parent::side_spans`): the
  fillet's rational law `z = h/q` with `q = (1,1,2)` where a fillet acts,
  linear elsewhere; a chamfer is exact in that law (numerator
  `a (h - z_s q) / b`). Sections of one side are certified jointly over the
  box of offset fractions (`jacobian::certify_families`, integer scaled
  Bernstein basis since `3653647`).
- Plugin (`plugins/solidcraft-trivariate/src/section_edges.rs`):
  `section_import` (operand check: rebuild + STEP comparison), `cap_edit`
  (resolve the picked cap edges to one contour, `history.treat_cap`),
  `history_step` (split-edge STEP with the history embedded),
  `commands::verify_solid`.

### 2.2 Native embedded operator (not yet routed in the plugin)

- `section_patches::edit_cap(body, NativeCapSelection { wall_feature,
  upper }, operation) -> NativeCapEdit { body, changed,
  protected_interfaces, certified_cells }` (`native_cap.rs`, commits
  `3b017bf`, `a0a59eb`).
- Support detected from the body: parents carrying the treated wall
  regions, and parents with a boundary node on the treated contour.
- Displacement field `D` and localization `sigma` fixed on each support
  parent's four sides (node values: mitered unit normal / 1 on the
  contour, 0 off it; linear between knot nodes) and extended by Coons into
  the received parent (exact at Greville points: bilinear per cell).
- Treatment span map (reviewer's localized height map, witness
  `tests/localized_cap_map_proof.rs`):
  `F = (X q + Dx p, Y q + Dy p, W q z_l + S (h - q z_l), W q)`, `S = W sigma`,
  `z_l` the linear height. On protected sides `D = sigma = 0`, so the map is
  the original linear extrusion (up to the gauge `q`): neighbours untouched.
- Composition: edits the **free w span** of each support parent (the span
  next to the requested cap that is still a linear extrusion, after exact
  degree elevation); earlier spans are copied exactly.
- Tests (`tests/section_patches.rs`): `native_cap_edits_keep_parents_outside_the_support`
  (two square holes, codec round trip, pre-refined parent of the other hole
  survives byte-identical, 4 changed / 4 unchanged parents, 2 protected
  interfaces, 10 certified cells, volume = mitered oracle
  `P r^2 (1 - pi/4) + 4 r^3 (5/3 - pi/2)` for fillets,
  `P c^2/2 + 4 c^3/3` for chamfers, four poses, refusal leaves input
  unchanged) and `native_cap_edits_compose_on_native_results`.
- Qualified class so far: **straight** treated pieces with rational unit
  normals; support parents whose free span is a polynomial linear
  extrusion (constant planar weight). Arcs and splines: not yet.

### 2.3 Certificates

- `jacobian.rs`: planar certificate with one admitted corner (D4),
  `certify_families(degrees, base, shifts, corner_choices)` (box family,
  k parameters, integer scaled basis).
- `jacobian3.rs`: exact 3D Bernstein certificate `det(H_u, H_v, H_w, H)`
  (= `W^4 J`), rails as `[Option<bool>; 3]`, subdivision up to depth 12.
  Rational arithmetic; it should get the same integer scaled-basis
  treatment as `certify_families` before it is used on spline supports.

## 3. Problems found (2026-12-06, owner test in SolidCraft)

Owner part: rectangle outline + closed spline hole, extruded; top cap.

| # | Symptom in SolidCraft | Verified cause | Status |
|---|---|---|---|
| P1 | Fillet on the spline top, then chamfer on the outline top refused (and the reverse order) | history path allowed a single operation per cap face (`cap_treatment_mixed_operations_on_one_cap`) | fixed by the shared height law (`953b2a4`), but see P3 |
| P2 | "This plugin used all 100,000,000,000 fuel" | one command built the body 3-4 times (`from_json`, `section_import`, `treat_cap`, `history_step`); each build spent 3.6 s in rational products of degree-26 polynomials (joint certificate) | fixed in `3653647`: integer scaled-basis certificate (3.6 s -> 57 ms) and cached history bodies (4.6 s -> 1.15 s per build). Remaining cost: about 0.4 s per build in the spline offset fit |
| P3 (fixed by S2) | Chamfer 1 mm on the outline, then fillet 2 mm on the spline: refused `cap_treatment_chamfer_shorter_than_fillet_on_one_cap` | the shared height law couples every contour of the cap face: the fillet's law would need a knot at an irrational parameter for the chamfer height. Same coupling refuses two fillets of different radii on one cap. **This violates embedded principle 3 (independence).** | open: strategy S2 |
| P4 (fixed by S1) | The owner sees the outline chamfer "on the vertical surfaces of the spline extrusion" | a ring parent spans from the hole to the outline; the chamfer adds a w knot (here `w = 11/12`) to that whole parent, so it crosses the spline wall too; `NurbsBody::split_raw_faces` (`src/nurbs_body/split_shell.rs`) exports **one STEP face per Bézier cell**, so the knot becomes a host edge. The spline wall stays one design region and is geometrically unchanged (no crease). **Violates principle 7.** | open: strategy S1 |
| P5 | "Une pièce doit être réparée…" after a fillet | most likely the known double reversal in the shared STEP writer (`same_sense = false` faces written reversed and with `FACE_BOUND .F.`); fixing it changes every published STEP under `docs/site/data` | awaits owner decision (recorded in STATUS) |
| P6 | The plugin still rebuilds from the recipe on every edit | `SectionHistory::body()` replays the planner; `edit_cap` exists but is not routed | open: strategy S3 |

## 4. Agreed strategy (owner request: do all three, in this order)

### S1. Host faces are design regions, not Bézier cells

**Done (2026-12-06).** `NurbsBody::split_raw_faces`
(`src/nurbs_body/split_shell.rs`) writes one face per design region: a
region covering one cell keeps its Bézier patch (byte-identical output); a
region covering several cells is the parent's side restricted to the
region rectangle (`region_surface`: exact knot insertion at the bounds,
then slicing), written as one `B_SPLINE_SURFACE_WITH_KNOTS` with its
interior knots (`ShellFace::knots`, `None` for every other producer, so
the shared writer's published output is unchanged). The loop is the chain
of the cells' exact boundary pieces, so vertices and sewing are as before.
`exact_axis_plane` handles multi-span nets (`ShellFace::net_shape`).
Test `host_faces_are_design_regions_under_knot_refinement` (corpus bodies
3, 7, 12, 17, 21 and a two-hole body with fillet + chamfer on one cap):
one host face per region in region order, unchanged under random exact w
knot insertions, closed export. Headless SolidCraft import
(`solidcraft-cli eval part.step`): two-hole body 5759.799404 mm3 (kernel)
vs 5759.799408 (SMLib), owner part with outline chamfer + spline fillet
17267.916844 vs 17267.916853, both closed; only warning: the known P5
"faces turned over". Remaining host edges on smooth walls: the vertical
seams between ring parents at the planner's cut points (parent
boundaries, not knots); removing them needs a face per region across
parents (merge of G1 neighbours), not in S1.

Goal: knots never show as host edges (principle 7, fixes P4).

- Change the split-edge shell so that each face is the part of one design
  boundary region inside one parent: a single B-spline surface with its
  internal knots, trimmed by nothing (the region domain is a knot-aligned
  rectangle of the parent's side). Faces are still split where regions
  split (wall / treatment surface / cut interfaces), and where parents
  meet.
- Keep the edge-pairing and face-ordinal contract used by the plugin
  (`split_edge_face_regions` returns the region of every face in STEP face
  order; host names `F<feature>:face:<i>`; an edge is named by its pair of
  faces). Update `PickResolver` only if the ordinals change shape.
- Edges of a merged face: the four boundary curves of the region rectangle,
  split at the vertices of the neighbouring faces (sewing must still close:
  a neighbour face may end at an interior knot of this face, so curves are
  split at every point where another face's corner lies on them).
- Planar regions are still written as `PLANE`.
- Acceptance: owner part with outline chamfer shows no edge on the spline
  wall (host face count of the spline wall = number of parents it spans);
  every corpus body still exports, sews and imports in SolidCraft with the
  same volume; `make check`; existing plugin tests; a generated test that
  inserts exact knots (`NurbsVolume::insert_knot`) into random parents and
  checks that the exported face count and the host face names do not
  change.
- Scope note: this touches only `export_step_split_edges` (plugin export),
  not the shared STEP writer used for published geometry (P5 stays with
  the owner).

### S2. Localized height per contour in the history path (fixes P3)

**Done (2026-12-06), commits after `756f552`.** What was built and learned:

- `cap_parent.rs` rewritten: each treatment group (contours sharing one
  operation on one cap side) keeps its own exact profile on its own height
  interval; the parent's height parameter is linear and broken at every
  treatment height; profiles are restricted exactly per span
  (`exact::polynomial::restrict_bernstein`), combined with the common
  weight `Q = prod q_g` (power basis, then Bernstein at the parent's
  w degree); consecutive spans share their joint row exactly (checked).
- `sigma_g` = x component of (`caps::unit_patch` - base patch): the treated
  contours translated by one (weights unchanged). On every other part
  (cuts) only the end controls move (one if the end is on the treated
  contour), interior controls stay (a straight part is degree-elevated
  first): otherwise a cut with both ends on the contour carries sigma = 1
  and the whole cap face of the patch is singular.
- Interior bubble: on parents with a fillet, the interior controls get
  `S - W/2` (sides unchanged): a parent between two treated walls of one
  contour would otherwise have sigma = 1 everywhere (Coons of ones). This
  forces degree >= 2 in u and v on such parents.
- 3D certification of the treated spans (`jacobian3`), rails: each
  fillet's contact rail (its walls at its cap), point rails at cell
  corners on the treated contour at the cap (sigma = 1), vertical rails
  over flat section corners. `jacobian3` now uses the exact face-support
  criterion (all coefficients >= 0 and a positive coefficient on every
  closed sub-face not contained in a rail), which admits higher-order
  zeros where rails meet; a float sampling refutation refuses folded cells
  early; `MAX_DEPTH` 4 (a deeper search only delays refusals; the ring
  planner then tries its next plan variant).
- Both refusals removed. Test `mixed_cap_operations_share_one_cap_face`:
  fillet/chamfer pairs of all size orders and two fillets of different
  radii on two holes of one cap, both orders, two poses: removed volume =
  sum of the exact oracles, order independent.
- Owner part: chamfer 1 mm on the outline + fillet 2 mm on the spline, both
  orders: accepted, removed 128.772161 mm3 vs 128.772158 for the two
  treatments alone. Headless SolidCraft import of the owner part (chamfer
  + fillet 1 mm) closed, same volume.
- Cost (native, release): about 0.6 s of certificates per build, plus
  about 1.2 s when a plan variant is refused first, plus 0.4 s of spline
  offset fit; a plugin edit builds twice (history load, edit). **Not yet
  measured in the wasm plugin**: if the fuel limit is hit again, first
  avoid trying plan variants whose cells fail, then reduce the w degree
  (spans without fillet do not need the product weight).
- The planar section family certificate (`certify_families`) was removed
  (no longer used).

Goal: treatments of different contours are independent.

- Replace the shared per-side height law in `cap_parent.rs` by the
  localized map of §2.2, one `sigma_k` and one displacement field `D_k`
  per treated contour `k`:
  `X q + sum_k Dx_k p_k`, `Z = W Q z_l + sum_k S_k (h_k Q / q_k - Q z_l)`,
  with the linear base parametrization `t` (so every treatment height
  `cap ± b_k` is a rational knot), `Q` the common weight (product of the
  fillet weights acting in the span, or a common degree-2 gauge), each
  fillet's profile restricted exactly (rational subdivision) to the sub
  spans between consecutive treatment heights.
- `sigma_k` by Coons: build it like the displacement field, as the
  homogeneous difference of a moved patch where contour `k` is translated
  by a unit vector (weights unchanged); the Coons construction
  (`coons::nets_forced`) is linear in the boundary data, so the difference
  is `W sigma_k`. Verify linearity in a unit test before relying on it.
- Certification: sections are no longer planar at a fixed `t`, so certify
  the actual 3D cells with `jacobian3` (rails: contact rail of each fillet
  on its treated wall at the cap; vertical rails over flat section
  corners). Port `jacobian3` to the integer scaled basis first (same
  technique as `certify_families`; it was the 3.6 s hot spot pattern).
  Fuel budget: one plugin command must stay well under 10^11 wasm fuel;
  measure with `--release` timings (target: < 1 s per build on the owner
  part).
- Removes both refusals `cap_treatment_unequal_fillets_on_one_cap` and
  `cap_treatment_chamfer_shorter_than_fillet_on_one_cap` (delete them and
  their test assertions; replace by oracle tests).
- Acceptance: on the owner part and on generated rings (outline + one or
  two holes, lines/arcs/splines), every pair of (fillet r1 / chamfer c1)
  on one contour and (fillet r2 / chamfer c2) on another contour of the
  same cap, all size orders, both operation orders: accepted, volume
  removed = sum of single-treatment volumes (exact oracle for
  lines/arcs, additivity for splines), body independent of order;
  near-miss refusals: treatment higher than the layer, offset reaching an
  arc centre, overlapping top/bottom treatments.
- The fillet's height law only changes inside its own contour's
  neighbourhood; away from all treated contours the map stays the linear
  extrusion, so the whole-cap singular face of the shared law disappears
  (only the contact rails remain singular). Record this in the
  regularity status (AGENTS §5).

### S3. Route the plugin to the native embedded operator (fixes P6)

**Owner decision (2026-12-06): option A**, recorded in
`docs/decisions/2026-12-06-native-edit-history.md`: the stored model is a
feature history (base section feature + ordered native edits with their
changed parents), replayed natively. Detailed design, in work order:

1. **`edit_cap` on curved contours, from the body alone** (no recipe, no
   planner):
   - `Extrusion::read`: accept rational parents (planar weight constant
     along w only, not across u, v).
   - Treated pieces: every side piece of a treated wall region (one per
     Bézier span), straight, arc (detected from its rational controls) or
     polynomial curve.
   - Node directions: at each node, the unit normals of the two adjacent
     pieces (`offset_fit::unit_normal`, rounded, at the piece ends); equal
     normals: common normal; straight-straight: exact miter; a curve on
     either side: `offset_fit::rounded_miter`. Neighbouring parents see
     the same adjacent pieces, so they compute the same node values.
   - Side displacement data (homogeneous, per unit offset `a`): straight:
     linear between nodes (as today); arc: concentric scaling of the side
     controls (exact, `caps::Field::arc_of` logic); polynomial curve:
     `offset_fit::fit` direction curve with the node directions at its
     ends, degree-elevated with the side (certified, bound `APPROX`,
     region metadata `offset_approximation`). Sides off the contour:
     linear between node values as today (zero off the contour).
   - Coons extension in the parent's own basis, exactly: elevate the
     parent in u, v to the side data degrees (exact), express each side's
     data on the parent's knot vector (common refinement), and set the
     coefficient `(i, j)` to
     `(1-xi_j) B_i + xi_j T_i + (1-eta_i) L_j + eta_i R_j - bilinear`,
     with `eta_i`, `xi_j` the Greville abscissae (a linear function's
     B-spline coefficients are its Greville values). Same for `sigma`
     (one on treated sides; on other sides end values only, interior
     controls zero) and the interior bubble of S2.
   - Profiles, spans and certification: reuse `cap_parent` (the treatment
     span map is the same formula); one localized treatment per edit, so
     the native edit is S2 restricted to the support parents.
2. **History v2** (`section_patches::history`): base recipe + vertex steps
   (planner, base feature) + `Vec<NativeEdit { wall_feature, upper,
   operation, changed }>`; `body()` = base body then `edit_cap` per edit;
   replace/remove = replay from the base with the modified list, refused
   atomically. Cache per prefix (the native state after each edit), so an
   appended edit costs one native edit, not a replay.
3. **Plugin**: `cap_edit` resolves the picked contour to its wall design
   feature and appends or replaces a native edit; `section_import` and
   `verify_solid` replay v2; `v1` documents are refused with a message
   asking to rebuild from the sketch.
4. **Acceptance**: the S2 tests replayed through v2 histories (same
   volumes as S2 within quadrature); the reviewer's end-to-end report on
   the owner part in SolidCraft (input body, changed parents, unchanged
   parents byte-identical, protected interfaces, certified cells,
   remaining limits); undo/redo; save/reopen; fuel within budget.

Goal: edits act on the stored native body (principles 1-2, 6).

- Persistence (owner decision needed if it changes the stored format; no
  backward compatibility required): store the native body
  (`native_nurbs_body_v1`) together with the history in the STEP embedded
  model, or store the history and replay **native** edits (`edit_cap`) on
  the base body instead of rebuilding with all caps. Recommended: history
  of native edits on the base native body, each step recorded with its
  support (changed parent ids) so that undo/replace can restore the
  previous native state.
- Extend `edit_cap` to the curves the plugin needs: concentric arcs (exact
  rational unit normal along the arc via the arc's own weights) and
  splines (certified normal fit from `offset_fit.rs`, bound `APPROX`,
  metadata `offset_approximation`). The displacement on a curved treated
  side is no longer linear between nodes: use the fitted direction curve
  as the side data of the Coons extension.
- Replacement (`cap_edit` "replaced"): restore the native state before the
  treatment and replay later native edits; refuse with the input unchanged
  if a later edit no longer applies.
- `section_import` operand check: compare the stored native body's STEP
  with the import (no recipe rebuild).
- Acceptance (end-to-end, as requested by the reviewer): on the owner part
  in SolidCraft: fillet on the spline top, chamfer on the outline top, in
  both orders and with chamfer < fillet; undo/redo; save/reopen; report
  input body, changed parents, unchanged parents (byte-identical),
  protected interfaces, certified cells, remaining limits.

## 4b. S3 progress and open items (2026-12-06, evening)

Done (commit after `21f9dc9`):

- **Locality of history edits.** `native.rs::build` passes to a parent only
  the treatments that move it (`moves`: cell nets compared after exact
  elevation to common degrees, so a different representation of the same
  map does not count). Parents away from the treated contours are
  byte-identical to the base body. Test
  `history_cap_edits_keep_parents_outside_their_support` (two square
  holes, fillet and chamfer on one hole, two poses).
- **SolidCraft check (owner part, plugin S1+S2).** Re-extruded body (18
  faces, one per design region); chamfer 1 mm on the outline then fillet
  2 mm on the spline: accepted, no horizontal edge on the spline wall.
  Fillet 4 mm on the spline then chamfer 1 mm on the outline: accepted
  with a test package asking 10^12 fuel; removed volume 102.667 mm3 =
  `P c^2/2 - 4 c^3/3` for the convex outline (P = 208 mm): exact.

Open items, in priority order (S3 continues with them):

1. **Cost (wasm fuel).** With the shipped limit (10^11) the order
   "fillet on the spline, then chamfer on the outline" fails: each plugin
   command rebuilds the previous state (operand check) and the new one,
   and the previous state already carries the expensive fillet
   certificate. Native release timings on the owner part: about 0.6 s of
   certificates per build, 1.2 s more when a plan variant is certified and
   refused first, 0.4 s of spline offset fit. Levers: do not certify then
   reject plan variants (or make refusal cheap), keep the product weight
   only in spans where a fillet acts, check the operand without a full
   rebuild. Test packages can ask more fuel:
   `scripts/package_solidcraft_plugin.py STAGE DIST --guest-ms 120000 --fuel 1000000000000`,
   then install with `plugin.install` and `approve: {fuel, command_groups:
   ["file"], folders: [companion]}` (a reinstall without these drops the
   `file` group and the companion folder). The shipped limit is an owner
   decision.
2. **Plan pinning (decision A) is not possible yet.** Applying the
   treatments on the base body's plan only (first plan valid without
   treatments) refuses valid cases: the owner part with chamfer 1 mm +
   fillet 2 mm (`cap_treatment_uncertified_cell` on the base plan, a later
   plan variant certifies) and corpus gen17
   (`cap_treatment_weights_changed`). So an edit may still change the
   partition. Needs a better interior extension or reparametrization
   (see item 4) before the native replay of S3 can rely on a fixed plan.
3. **Bodies created before S1** are refused by the operand check ("the
   stored section history does not reproduce the selected feature"):
   rebuild them from the sketch (no compatibility, owner rule).
4. **Paused by the owner (2026-12-06): large treatments facing each other
   in one block.** Example: fillet 4 mm on the spline, chamfer 6 mm on the
   outline: refused `cap_treatment_uncertified_cell` (5 mm passes),
   although the treated surfaces stay about 2 mm apart at the cap. The
   embedded map extends the boundary displacements by a fixed linear
   (Coons) blend across the whole block, which is injective only while the
   displacements are small against the block width; between two treated
   walls the band shrinks from about 8 mm to about 2 mm. Not diagnosed
   (true fold or certificate depth). Owner: this needs a
   reparametrization; to be handled after the current work is functional.
   Leads: displacement localized in a band near each contour (exact knot
   insertion in the support parents), interior controls optimized for the
   minimal Jacobian, deeper certificate.
6. **Vertex where three treated edges meet (cube corner), 2026-12-06.**
   Diagnostic `print_cube_three_edge_vertex` (cube 20 mm, vertical edge at
   one corner treated, then the whole top contour), oracle: SolidCraft's
   own fillet/chamfer (SMLib, `solidcraft-cli run`) on the same edges:
   - vertical fillet 2 + top fillet 1: removed 33.789172 mm3 vs SMLib
     33.789171; vertical fillet 3 + top chamfer 1: 76.722726 vs 76.722726;
     both imports closed. Works when the cap offset stays inside the
     vertical fillet's arc (cap size < vertical radius).
   - refused: equal radii (the classic three-equal-fillet corner, a
     spherical corner patch in SMLib) and cap radius > vertical radius
     (`cap_treatment_offset_reaches_arc_centre`: the offset arc collapses
     to its centre or inverts; needs a degenerate vertex patch or a
     different topology); any cap treatment after a vertical chamfer
     (`cap_treatment_irrational_edge_normal`: the 45 degree segment has
     an irrational unit normal; lines are not yet routed to the certified
     approximation used for curves); only the edges at one corner
     (partial cap contours are not supported).
   **Lot C (three equal fillets at a vertex), opened 2026-12-06** from the
   reviewer material in `docs/reviews/2026-12-06-three-fillet-vertex/`
   (torus to sphere limit, exact 18-control sphere octant, SymPy oracle,
   whole-cube oracle 82.200612200851 mm3 for R = a = 2 mm).
   - C0 done: `Field::admits` accepts a zero residual arc radius (the full
     offset is reached only at the cap, so the arc collapses to its centre
     on the cap boundary); a negative radius is still refused. Test
     `cube_vertex_with_three_treated_edges` asserts the two accepted cases
     against the analytic oracle, the refusal of `a > R`, and the current
     refusal of the equal case.
   - Finding for C1: with the collapse admitted, the construction runs and
     the exact 3D certificate finds a **true fold** (negative coefficient
     at a cell corner, so a negative Jacobian) in the corner cell. The
     ring planner put a patch corner at the middle of the vertical
     fillet's arc (a flat D4 corner): both halves of the arc lie on two
     adjacent sides of one cell, both collapse to the arc centre at the
     cap, and the Coons blend near that corner is of second order
     (`P - c ~ u v (...)`) and folds. C1 must therefore give the corner
     cell a single collapsed side (the arc as one side, patch corners at
     the arc ends, as in the reviewer's octant where only `t = 1`
     collapses), or use the exact octant map locally with exact
     interfaces.
   - **C1 done (2026-12-06) for the whole top contour.** The ring layout
     now prefers, at equal turning, patch corners at junctions over
     corners inside a curve (`coons::corner_sets`: both adjacent pieces
     curved = inside; turning compared at `TURN_RESOLUTION`, since a
     smooth joint inside an arc rounds to about 1e-17). The vertical
     fillet's arc is then one side of the corner cell, the cap offset
     collapses a single side, and every cell is certified. Contours that
     are entirely curved (circles, splines) keep their corners (all nodes
     equally inside). Corpus and all suites unchanged.
     Results (cube 20 mm, R = a = 2 mm, whole top contour): kernel
     82.200612 mm3, our STEP measured by SMLib 82.20061220085, SMLib's own
     rolling-ball fillet 82.20061220085, analytic oracle 82.200612200851;
     import closed (only the P5 warning). Test
     `cube_vertex_with_three_treated_edges`: equal radii 1 and 2 and the
     unequal cases in four poses (quarter turns, translations, scale 2),
     `a > R` refused, refusals atomic.
   - Still open in lot C: only the three edges at one vertex (partial cap
     contours), the equal chamfer case (cone apex), `a > R` (topology
     change), the native edit path (S3) for this construction, and an
     explicit check that the corner surface is the exact sphere.
   - **C1 qualified (2026-12-07, LOT 1 of the overnight mission).** Test
     `tests/three_fillet_vertex.rs`: on the cube with three equal fillets
     (r = 1 and 2), every Bézier face of the `cap_fillet` regions is
     exactly the corner sphere `(X - (20-r) W)^2 + (Y - r W)^2 +
     (Z - (20-r) W)^2 - r^2 W^2 = 0` or one of the four straight-edge
     cylinders (identities checked coefficient by coefficient in the
     integer scaled Bernstein basis of the real controls), and the sphere
     meets the y=0 cylinder, the x=20 cylinder and the vertical fillet on
     their tangency seams (`X = cx W`, `Y = cy W`, `Z = cz W` exactly on a
     boundary curve: equal gradients). `coons::corner_sets` now applies
     the turning resolution and the junction preference from the
     candidate preselection (so junctions are not dropped among the 7
     candidates). `cube_vertex_with_three_treated_edges` also checks a true
     3D homothety (plane and height x2: removed volume x8).
7. Plugin selection by MCP: edges are passed as `{"type": "edge", "body":
   ..., "index": i}` (a point alone has no host index).

## 4c. Overnight 2026-12-07 (branch `claude/overnight-s3`)

See `docs/reviews/2026-12-07-overnight-handoff.md`. Done: exact sphere and
tangency proof (lot C1), `edit_kind` (`embedded` / `repartitioned`),
trusted replay of saved histories (plan variant recorded, one certified
state per plugin command), full headless SolidCraft acceptance path with
the shipped limits (both orders, replacement, undo/redo, reopen + third
edit, refusal), reference documentation (`docs/architecture/`,
`docs/math/`, `docs/figures/kernel/`) and tutorials (`docs/tutorials/`).
Not done: `edit_cap` on arcs/splines, `section_history_v2` on a stored
body, plan pinning (blocker note), cheap refusal near the admissible
limit.

## 4d. Lot 2 resumed (2026-12-07, branch `claude/overnight-s3`)

Owner review of the overnight handoff: lot 2 (native `edit_cap` on curves)
comes first; no parallel work before a first native curve is qualified.
Report separately the edit engine (`native_parent_edit` /
`section_rebuild`) and the partition change (`unchanged` /
`repartitioned`). A reused certificate must be bound to the checked
geometric state and validation context, never to a JSON plan flag alone.
D3 (sidecar) holds the storage location; history v2 stays the parametric
model (documentary amendment to prepare, not blocking lot 2).

Progress:

1. **Arcs, done.** `edit_cap` (now `section_patches/native_cap/`, split
   into `mod.rs` and `contour.rs`) reads rational parents (each vertical
   column with its own planar weight), classifies each treated side piece
   exactly (`geometry::exact_circle`: centre from the end normals, the
   identity `(X - cx W)^2 + (Y - cy W)^2 = rho^2 W^2` checked on the
   power-basis polynomials, rational radius), and offsets arcs
   concentrically on the homogeneous controls (`W D = s (X - c W) / rho`,
   same degree and weights). Side data and the Coons extension are
   homogeneous (`W D`, `W sigma`). Material side: along the cut from a
   piece end (the off-curve middle control gave the wrong sign on curved
   rings). Point rails at cell corners on the contour at the cap. Layered
   bodies: only wall pieces and support parents at the body's cap.
   Refused: an arc meeting another piece at a non-tangent corner
   (`native_cap_arc_corner_not_tangent`). Tests:
   `native_cap_edits_offset_circular_arcs_exactly` (four poses incl.
   x2, exact control-by-control concentric check at the cap, Pappus
   volume, composition with a bottom chamfer, square hole parents
   byte-identical, near-miss refusal with input unchanged) and
   `native_cap_edits_of_generated_circular_holes` (60 seeded corpus
   instances).
2. **Polynomial splines, done.** Any other polynomial side piece is a
   `Curve`: its node normals are the rounded unit normals of its end
   tangents (rounded miter where a curve meets another piece, as in the
   history path); each curve piece is fitted once (`offset_fit::fit`,
   bound `APPROX / a` on the direction, so the surface deviates by at most
   `APPROX`), and the support parent is degree-elevated exactly along that
   side to the fit's degree (the interface comparator compares unchanged
   neighbours on common elevations). Treatment regions carry
   `offset_approximation` (method, bound). Tests:
   `native_cap_edits_offset_spline_holes_within_approx` (four poses incl.
   x2, a square hole byte-identical, Steiner volume within wall area x
   APPROX, agreement with the history path, composition, atomic refusal)
   and `native_cap_edits_of_generated_spline_holes` (seeded convex G1
   cubic contours, 3-5 spans: 63 edits pass; 9 refused, all on 3
   contours where the history path also failed on the base plan and
   succeeded only on plan variant 2: the base partition's ruled parent
   between a straight outline and a strongly curved spline folds once the
   spline side moves (float Jacobian -4.9 for a 1 mm chamfer), the
   plan-pinning limit, not a native defect).
   Still open in this class: rational non-circular curves
   (`offset_fit` needs constant weights; tangent numerator
   `X'W - XW'`), and the untreated cells of the free span are re-certified
   (stricter than the history path, which inherits their certificate).
3. **Native composition, done.** `section_patches::NativeHistory`
   (in memory): base body + ordered `NativeEdit { selection, operation,
   changed }`, native state kept per prefix (append = one `edit_cap`),
   `replace(k)` / `remove(k)` replay the later edits from the state before
   `k` (never the planner), all or nothing; `undo`. Test
   `native_histories_compose_replace_and_remove_edits`: circle fillet +
   circle chamfer + square fillet, replacement (equals a fresh history of
   the new list), removal, atomic refusal, an exactly refined witness
   parent byte-identical throughout, oracles (Pappus, mitered offset).
4. **Treatments of several contours of one cap, done natively.**
   `edit_cap` no longer needs a free span at the cap: it reads the section
   and the affine height map `z(w)` from any plain span, inserts the
   treatment height as a w knot (exact), and composes on every span of
   the interval with the parent's current map: `X = q X1 + p Q (W Dx)`,
   `Z = q Z1 + Q S (h - q z_l)`, `W = q W1` (`W1 = W Q` checked
   separable), which is the S2 product map built one edit at a time
   (`native_cap/spans.rs`). S2's localization rule is reused: off the
   contour, sigma keeps only its end values (degree >= 2 in u, v, exact
   elevation), so two treatments across a cut never sum to one (without
   it, two fillets of one cap gave a singular cap face); the S2 interior
   bubble is not needed. Earlier fillets of the same cap keep their rails
   (from the regions' `contact_rails`). One treatment per contour and cap
   (`native_cap_contour_already_treated`; replacement is a history
   transaction); opposite-cap overlaps refused. Test
   `native_cap_edits_compose_on_one_cap`: outline + circular hole on
   shared ring parents, chamfer/fillet, fillet/chamfer, fillet/fillet,
   different sizes, both orders give byte-identical parents, volumes =
   sum of oracles, equal to S2's.
5. **Fold vs inconclusive.** `jacobian3::verdict` returns `Certified`,
   `Negative(point)` (exact value, from the floating refutation, a corner
   during subdivision, or a 33^3 dense search on the refusal path) or
   `Inconclusive`; codes `native_cap_cell_folds` / `_inconclusive` and
   `cap_treatment_cell_folds` / `_inconclusive`. The owner's mixed case
   on the base plan is a proven fold (blocker note updated).
6. **Reporting and certificate reuse, done.** The plugin payload reports
   `edit_engine` (`section_rebuild` today; `native_parent_edit` once
   routed) and `partition_change` (`unchanged` / `repartitioned`) instead
   of `edit_kind`. The trusted replay of a saved history is bound to the
   checked state: the replay record carries `body_digest` (SHA-256 of the
   certified body's JSON, `src/digest.rs`, FIPS 180-4 vectors tested) and
   `context` (kernel version, certificate method and depth, `APPROX`,
   `QUANTUM`); the uncertified replay is used only when the context is the
   current one and the rebuilt body has exactly that digest, otherwise
   the body is certified again (tampered variant, digest or context
   tested).
7. Routing the plugin's cap edits to `edit_cap` + `NativeHistory` with the
   D3 sidecar: decisions approved (D-S3.1 to D-S3.3, see
   `docs/decisions/2026-12-07-native-history-storage.md`); S3 integration
   brief, §4e.
8. Cost.

## 4e. S3 integration (owner brief 2026-12-07, lots 1-6)

LOT 1 (library), done:
- `NativeHistory` records the engine of every edit (`NativeParentEdit`, or
  `SectionRebuild {variant, on_base_plan, reason}` after a fold or an
  inconclusive certificate, through a `Source`); intermediate states are
  optional (rebuilt from the base on demand), `rebase` replays the edits
  on a new base (section change).
- `NativeFeature` (`native_feature.rs`): UUID, base `SectionHistory`
  (recipe + vertical steps, planner), `NativeHistory`, revision codec
  `native_feature_v1` with body digest and certificate context; reading a
  revision reuses the stored state when digests and context match (no
  planner), rebuilds and certifies from the definition when the context
  differs, refuses any other inconsistency (digest, UUID, an edit missing
  from the state). Reference `native_feature_ref_v1`, revision paths,
  derived UUIDs, controlled duplication.
- Side data of `edit_cap` made intrinsic (the same segment may carry
  different homogeneous weights in two parents, e.g. a common factor):
  `D(t)` linear, `sigma(t) = s0 (1-t)^2 + s1 t^2` off the contour, times
  the segment weight `W(t)`, with exact elevation to `deg W + 2`. Found on
  an outline treatment of a two-hole part (interface mismatch).
- S2 treatment regions now record `contact_rails` like native ones.
- Tests: `native_features_persist_and_resume_native_edits`,
  `native_features_report_section_rebuilds_after_folds`.

LOTS 2-6, done:
- Plugin (`section_edges.rs`): extrusion creates a `NativeFeature` and its
  first revision; cap edits call `NativeFeature::cap_edit` (native or
  reported rebuild), vertical edges `push_step` / `replace_step`; every
  command writes a new immutable revision, read back, then edits the
  timeline; payload `edit_engine`, `partition_change`, `fallback_reason`,
  `changed_parents`, `uuid`, `revision`, `identity`. `section_history_v1`
  imports are refused with a re-extrude message (D7). Operand checks of
  solid publication read the referenced revision.
- `edit_cap` refuses a treatment taller than the layer before any curve
  fit (`native_cap_treatment_exceeds_layer`); `offset_fit::fit` is
  memoized (pure function of exact inputs).
- Headless scripts: `build.sh` (package with shipped limits),
  `acceptance.py` (scenarios A/B), `fallback.py` (D-S3.2 on a design).
- Reception report `docs/reviews/2026-12-07-s3-integration/README.md`;
  S4 draft `docs/plans/2026-12-07-s4-features-after-treatments.md`.
- Open: the reported rebuild after a fold exceeds the guest limit on the
  user design (native attempt ~3 s + rebuild ~6 s native code); GUI not
  exercised; `make check` / T3 at integration.

## 5. Facts and pitfalls learned (do not rediscover)

- Exact offsets of general curves are impossible
  (`docs/results/s3-native-edge-feasibility.md`): spline contours use the
  certified normal fit (`offset_fit.rs`, `|d - n| <= APPROX / a`), lines
  and arcs are exact.
- Spline coordinates are put on the dyadic grid `2^-10` mm
  (`sketch_input.rs`) to keep exact nets inside `i64`; nanometre
  denominators overflow once conforming knots restrict a curve.
- i64 overflow of spline caps was solved by splitting curve sides at the
  patch knots before offsetting (`split_curves_at_knots`), rounded miters
  at curve junctions, and the lowest admissible fit degree.
- Homogeneous controls are `[X, Y, Z w, w]` in i64 via
  `curved_skeleton::integral_controls`; control index `(i*sv + j)*sw + k`,
  w fastest.
- Fillet profiles: upper `q = (1,1,2)`, `p = (0,0,2a)`,
  `h = (z0, z0+b, 2(z0+b))`; lower is the reversed profile; chamfer linear.
  With the shared (non-localized) law, `dz/dt = 0` on the whole cap face
  of the layer: a whole-face singular set, which the localized map removes.
- The interface comparator accepts different representations of the same
  map (common refinement, degree harmonization, cross products); it
  refuses only a different parameter-to-point map.
- Rational (`BigRational`) polynomial products are the dominant cost in
  wasm; use integers in the scaled Bernstein basis (coefficients times
  binomials: products are convolutions, signs unchanged), convert to the
  rational Bernstein form only for subdivision.
- `jacobian3` row order: `det(H_u, H_v, H_w, H)`; with `H` first the sign
  flips (three transpositions).
- Python edit scripts must match the rustfmt-formatted text (re-read the
  file before string replacement).
- The plugin runs in a wasm guest with a fuel limit of 10^11 instructions
  per command; `GUEST_MS=120000` raises the wall-clock limit only.

## 6. Order of work and stop rule

1. S1 (export by design region), then S2 (localized height per contour),
   then S3 (native routing and persistence). One capability per commit
   series; keep each under about 800 net lines of production code.
2. After each: narrow tests, then all of `tests/section_patches.rs`,
   `--lib`, the plugin tests, then a SolidCraft check on the owner part.
   `make check` and `make check-published-geometry` at integration
   (`check-published-geometry` has a pre-existing failure on
   `bench_poly_seeded_convex_20`, identical on `origin/main`).
3. Update `docs/STATUS.md` and `docs/decisions/2026-12-06-section-history-model.md`
   (provisional, awaits owner approval) at the end of each step.
4. Stop rule: if the Coons linearity for `sigma_k` fails, or `jacobian3`
   cannot certify the localized fillet cells on spline supports within the
   fuel budget after two general approaches, write
   `docs/blockers/2026-12-xx-<topic>.md` and ask the owner.

## 7. Owner decisions pending

- P5: fix the double reversal in the shared STEP writer (changes published
  STEP assets).
- S3 persistence format (native body stored with the history vs native
  edit replay): no compatibility layer is needed (owner rule), but the
  format is an architecture change (AGENTS §3.2: decision record).
- Approval of the provisional decision
  `docs/decisions/2026-12-06-section-history-model.md`.
