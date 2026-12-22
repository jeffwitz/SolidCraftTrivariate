# Construction routes before retirement

Capability review · 2026-12-22 · source `12040f93` · **no migration**.
The station operator is an explicit choice. It does **not** replace any
`build` arm or the plugin's extrusion/revolution commands today. No entire
class has a retirement record here. The [T3 failure](../../blockers/2026-12-22-closed-collar-t3.md)
blocks integration, not investigation on an isolated branch.

## Where to start

* [Index by family](families.tsv) — 49 input tags, 24 modules handling the
  `build` / `audit` arms in [interchange.rs](../../../src/interchange.rs).
  A module is not a constructor count. For example `bracket_json` handles
  16 tags; a *single* tag, `sketch_layers_v2`, has several implementations.
* `python3 -B docs/reviews/2026-12-22-construction-routes/inventory.py inputs`
  lists the actual paths, including indices into corpora. Filter the first
  field by family. A zero in the index means **no witness in that column**,
  not unused code. See [outside the replay](#outside-the-replay).
* Compare [the entry points](#which-solid-is-built) before comparing nets.
  An analysis view, an edit engine and a geometry constructor are different
  things. Never count the same sketch twice as evidence of migration.

### Which solid is built?

Paths below are relative to `src/` unless otherwise indicated.

| Entry or consumer | Construction and retained responsibility | Relation to stations |
|---|---|---|
| `main.rs` → `build`, SolidCraft companion recipes | `interchange::build` → family adapter → model → family audit. `audit` additionally accepts treated complexes with replayable history. | Never dispatches to `compile_station`. Stored blocks, ownership, solver and STEP consumers remain. |
| `sketch_layers_json::build` | `face_profile_nurbs_input::dispatch_build` tries `curved_skeleton` and the rational v2 builder before ordinary layer planning. Internal layers, operations, design faces and partition records matter. | Only a complete through-only section is a direct L1 candidate. The same tag does not select the same route. |
| `plugins/solidcraft-trivariate/src/lib.rs`, `section_edges.rs` | On a new sharp v2 insertion, `rings` tries `NativeFeature::new` through `SectionHistory`; the explicit `legacy` choice or reported planner refusal goes to `interchange::build`. Saved edits have their own replay rules. | No station switch on insertion or edit. `native_body` delegates to `native_body_rings`; do not count the alias as another planner. |
| `section_patches/native_feature.rs` → incremental history | `NativeFeature::new`, `native_history`, `native_cap`, `through_cut`, `transverse_profile`: later treatments, pockets, entity selection and regeneration. `native_body_conforming` is also a separate library option. | Straight bare material sometimes overlaps. A station revision is not an edit-history replacement. |
| `NativeFeature::compile_sweep`, `examples/compiled_sweep.rs` | `section_patches/compiled_sweep` (U1), including floor stations, local cavity edits and the distinct rim path. `sweep_view`/`rim_spans` derive views; `analysis_recipe::prepare` still handles raw/unmigrated inputs. | Blind material, rim edits, source clocks and fitted integration are **not** supplied by L2. Do not remove U1 as an old extrusion. |
| `revolve-sketch` and plugin `face_extrude.rs::revolved` | `revolution::revolve` uses ring parents, arbitrary admitted integer degrees, bounded final-angle error where needed, and `revolution/axis.rs` for admitted axis contact. | L2 `Law::Turn` only for 1–4 whole quadrants strictly clear of the axis. Keep the rest, including the plugin. |
| `NativeFeature::compile_orthogonal_crossing`, `section_patches/side_exit` | Full-definition graph/rectangular crossings; separate oblique first-hit removals. `transverse_profile::mixed` also exposes its own atlas. | Transport does not subtract material, construct the moving intersection, or certify the remaining stock. |
| `edge_ops::treat_edges`, `edge_treatment_complex`, `embedded_edge_edit` | Legacy audited complex, selection/propagation, persisted operations, boundary and map checks. **This** is the T3 blocker, not `stations::sweep`. | No station equivalent. Preserve counterexamples and refusals. |
| `compile-station-solid` → `NativeFeature::compile_station` | `stations/recipe.rs` selects extrusion/turn, sweep/polyline or loft. `regular_section` + `store::lift` serve the rigid laws. `loft` constructs its own common charts. `audit-native-feature` checks the stored revision. | Opt-in `station_solid_v1` within `native_feature_v1`; geometry, map, condition and deferred field status stay distinct. |
| Other CLI/API work | `crossed-boolean` → `g2_cross_plate::boolean`, `compose-axial` → `composed_axial`, `cover-cylinder` → `cylinder_tensor_covers`, `annulus-edges` → `annulus_edges`; import/preview and the `solidcraft_*` adapters can also synthesize recipes. | Not a second spelling of `build`. Preserve their inputs and downstream callers separately. |

### Reading the family index

`positive` and `refusal` are **expected** outcomes from the repository's
[replay inventory](../../../tests/references/replay_geometry_recipes.py).
The matching `bcfce3e6` replay (same `src` tree as `12040f93`) recorded
187 builds with audit and 68 refusals preserving output. These 255 named
entries are 250 distinct sorted-key recipe JSON values across 32 tags,
**not** a sample of 255 station inputs, nor a count of physical shapes.
The three explicitly excluded files remain `excluded` in `inputs`.

`docs`, `plugins` and `negative` count additional tracked `*.recipe.json`
files (including plugin *test* companions and counterexamples). `mechanics`
counts the top-level `recipe` in `tests/references/*jobs/*.json`. These
columns record references only, not success. Do not add them as independent
trials. The `inputs` view also lists `inclined_crossed_tools_v1` and
`station_solid_v1` separately: neither is an `interchange::build` family.
It does not recursively count saved outputs, STEP, scripts, generated-only
fixtures, archived ZIPs or private documents.

| Class in `families.tsv` | First comparison, not permission to remove |
|---|---|
| `polygon_json`, `circular_polygon_json`, `nurbs_multiloop_json`, `nurbs_sketch_json`, `sketch_layers_json`, `curved_sketch_audit` | A normal prism with disjoint through holes can overlap L1/L2. Top shift, exact rational parameterization, operations, names, partial depth, contacts or layers require separate checks. No implicit format conversion. |
| `circular_bend_json`, `ruled_json`, `rational_sector_json`, primitive sweeps in `g2_cross_plate_json` | Compare an off-axis bend, or a supported pair of parallel sections. Similarity with rotation, arbitrary sector ends, periodic seams, basis and chart semantics are **not** matched by the names of the laws. |
| `counterbores_json`, `countersinks_json`, `interval_bores_json`, `coaxial_json`, `orthogonal_json`, `orthogonal_sketch_json`, `face_profile_audit` | Depth events, taper, counterforms, feature programs, attached cuts and stock history are not equivalent to transporting a loop. |
| `nurbs_cross_json`, plate and pocket in `g2_cross_plate_json`, `oblique_pockets_json`, `box_cylinder_boolean_json`, `axial_json`, `affine_image` | Resolve interactions or transform a complete model. An affine image recursively needs its input builder. |
| `bracket_json`, pairs in `interchange` | Section controls, moving/overlapping bores, pockets, bracket and analytic pair oracles. Preserve physical references independently of what becomes of their constructors. |

### Outside the replay

Of the other 17 tags, five have named inputs elsewhere: `affine_image_v1`,
`axial_boolean_v1`, `box_cylinder_boolean_suite_v1`, `curved_sketch_layers_v1`
and `circular_bend_v1`. In particular three mechanical jobs embed bends.
The 12 zero rows have further leads; these are **not** execution counts:

| Zero-row family stems (all `_v1`) | Source to inspect before retirement |
|---|---|
| `exact_bore`, `movable_bore`, `pocket_depth`, `overlap_bore` | `tests/references/j4_exploratory.py`, `tests/overlap_bore.rs` |
| `travelling_bore`, `travelling_bore_bounded`, `crescent_pocket` | `tests/references/travelling_bore.py`, `tests/references/crescent_pocket.py` |
| `parameterized_bracket` | `examples/bracket_radius_sensitivity.rs`, `tests/references/adaptive_package.py` |
| `nurbs_cross_bores_bounded`, `rational_sector_prism` | `tests/references/nurbs_cross_oracle.py`, `tests/rational_sector.rs` |
| `ruled_section_sweep` | `tests/references/ruled_sweep.py`, `tests/ruled_sweep_audit.rs`, `examples/ruled_mechanics.rs` |
| `polygon_countersinks` | `tests/countersinks.rs` exercises the **typed** constructor. `mechanical_job.rs` and `boundary_shell.rs` recognize the method. Not proof of JSON round-trip coverage. |

## What the station comparisons actually show

`tests/station_operator.rs` compares `native_body_rings` and `revolution::revolve`
with line and turn witnesses, **not** every polygon adapter or U1. To expose
the boundary of the directly reusable class, [probes.py](probes.py) wraps
each complete v2 input from the replay in an identity-frame station line
of its own height. It neither discards operations nor approximates a curve.
On the replay's release CLI `bcfce3e6`:

* `embedded_perforated_plate`, `revolve-hole`, `revolve-section`, `gen03`,
  `gen20`, `perforated_mixed_cap`, `perforated_mixed_spans`, `perforated_section`
  and `three_edge_replay/plate` produced exact-on-input station bodies with
  single coverage, strict closed spans, certified condition and deferred
  analysis. Saved definitions matched, `definition_reproduces_body` was
  true and a nonempty STEP was emitted. These are **extrusion** probes,
  including the two files named `revolve-*`; no later edits were simulated.
* [A smooth rational outer circle](../../../tests/references/nurbs_profile_lineage_v2.recipe.json)
  builds on the block route but L1 returns `face 0: fewer than three true corners`.
  Do not invent sharp corners at knots or silently switch constructors.
* [The seven-span pocket](../../../tests/regressions/section_patches/seven-span-pocket.json)
  is an expected refusal in the block replay. The station section also
  refuses it: the cut is not through. Both station refusals preserved the
  sentinel byte for byte.

Self-replay and STEP generation are **not** independent material equality,
OCCT readback, host persistence, mechanics or a new scientific gate.
For [lofts](../../capabilities/ruled-lofts.md) the distinction is similar:
compatible rectangular/circular collars and global diagonal affine changes
already handle some holes. The general moving polygon dissection still
requires one solid loop. A trapezoid or deformed hexagon with an independent
hole needs a common moving partition and a non-contact proof over the whole
height. Different polygon corner counts need an explicit correspondence.
A polygon/circle join additionally needs a visible centre and regular core;
concavity alone is not the test.

## Code, not just tags

A clean `cargo check` on `12040f93` (Linux, rustc 1.99.1) reported all 501
tracked Rust files under `src/`: 490 normal library inputs, `main.rs` and
10 additional files for library tests. Physical `wc -l` total **186,749**
(184,915 in normal input files; 1,834 in the ten test-only files). This
includes comments and inline tests. A dependency is not a runtime call,
linker retention, CPU cost or evidence that every function is needed.
No whole file was left unaccounted for by this check.

The `modules` view counts paths, not removable lines: `section_patches/`
34,662 including `transverse_profile` 9,298; `edge_ops/` 17,082;
`stations/` 2,127. Do not sum a subtree and its parent. In particular
`native_body` forwarding to `native_body_rings` is not a second geometry
implementation. The old bend and ruled groups (builder, adapter, audit)
are 585 and 469 lines respectively; both include proof machinery.

**Four JSON files are compile inputs of the normal library.** This is a
more concrete cleanup list than targeting the longest file. It does not
count literals embedded directly in Rust.

| Source | Current coupling | Safe next investigation |
|---|---|---|
| [oblique_pockets_json.rs](../../../src/oblique_pockets_json.rs) | Compares the **entire** recipe to `tests/references/oblique_blind_pockets.recipe.json`, then calls the argument-free builder. This is a fixture gate, not a geometric predicate. The plugin companion carries the same bytes. | First geometry debt. Account for the published positive, negative, plugin and rendering uses. Isolate the experiment or generalize construction **and** admission. Never just remove the equality test: that would build the same material for unrelated inputs. This is not the general first-hit exit. |
| [crossed_bending.rs](../../../src/crossed_bending.rs) | `source_net` compares the sketch pair with `tests/jobs/crossed_partial_rise3.recipe.json` and restricts rises. `conforming_bending` also uses it. | Preserve the two study controls and the unsupported-input refusals; do not broaden solver admission by deleting a guard. |
| [pocket_convergence.rs](../../../src/pocket_convergence.rs) | `tests/references/blind_bilinear_pocket.recipe.json` feeds `solve`; `docs/site/data/plate_blind_pocket/plate_blind_pocket.model.json` feeds the published study **and** the layout signature used in `inherited_space`. | Separate benchmark-only entry points from the qualified field selector; prove the replacement selector independently before changing it. |

## Order of work

1. Keep `main` closed until a complete T3 passes. Fix the PH collar on its
   own branch; no ignored tests or weaker oracle. See also the separate
   [two-bend counterexample](#separate-two-bend-storage-witness).
2. For speed, start at `nurbs_interface::face_pieces` inside a single
   `NurbsBody::validate_structure` call. Test bounded reuse on one immutable
   revision, including reversed/partial links, coverage, budgets and mismatch
   diagnostics. No global cache keyed by mutable IDs. The [original cost
   study](../../results/station-sweep-cost.md) did not measure a speedup.
3. For the first possible **station** migration, isolate positive-height,
   untreated, unshifted through sections with a proven regular layout.
   Compare the actual existing creation and edit path, not just the bare
   ring witness. Keep blind, smooth unsupported and treated paths separate.
   Off-axis quarter turns are a second candidate; retain axis fill and trim.
4. Review the fixture dependencies above separately. A study can move to
   an offline control without declaring a CAD class generally supported.

**Retirement checklist per class** ([U0](../../decisions/2026-12-20-single-compiled-volume.md),
[U0-E](../../decisions/2026-12-21-deform-before-repartition.md),
[U0-R](../../decisions/2026-12-21-rust-production.md),
[U0-S](../../decisions/2026-12-22-station-solids.md)): name the predicate and
list creation, saved revisions and callers. Require independent material
and mechanical checks, STEP and host presentation, selection lineage across
edits, save/reopen, undo/redo, atomic negative cases and frozen regeneration
resource evidence. Verify Rust delivery with no Python fallback. Preserve
one authoritative body, deform before repartitioning, keep historical
controls, never switch engines implicitly and obtain owner review. A green
T3 is necessary here, **not sufficient** for any of these retirements.

### Separate two-bend storage witness

Use the published [plate section](../../results/general-sweeps/plate.recipe.json)
unchanged, lengths 22/24/26 mm, transported normals `(-1,0)`, `(0,-1)`,
radii 40/50 mm. The first turn is 90°. Only the second half-angle tangent
changes. On the same release CLI, `404026225835/1000000000000` (about 44°)
refused with `rational homogeneous net exceeds i64`; the sentinel survived.
`2/5` (about 43.603°) built exactly with certified condition. **Not the
owner's original recipe**, and changing the angle is not a fix. These are
engineering witnesses, not a timing study or a new reserved draw.

A debugger trace hit `stations::store::lift` → `stations::path::rounded::compile`
→ a second `store::lift`. Thus the retry was taken. The grid applies to
matrices before exact restrictions and products with the section; the
reduced integers of the whole parent still have to fit. Inspect the final
encoding without changing the ideal path or rounding volume controls.
Do not infer that the PH problem has the same remedy.

## Reproduce from the repository root

```sh
v=docs/reviews/2026-12-22-construction-routes
python3 -B "$v/inventory.py" families | diff -u "$v/families.tsv" -
python3 -B "$v/inventory.py" inputs
python3 -B "$v/inventory.py" modules
mkdir -p target
cargo check --locked --offline --lib --bins --tests --message-format=json > target/routes.jsonl
python3 -B "$v/inventory.py" deps --cargo-log target/routes.jsonl
cargo build --release --locked --offline --bin solidcraft-trivariate
python3 -B "$v/probes.py" target/release/solidcraft-trivariate
python3 -B "$v/probes.py" target/release/solidcraft-trivariate --bends
```

Use a clean worktree and private Cargo target directory (adjust the CLI
path if configured). The review helper reads the current formatted match
arms, the existing replay enumerator and Cargo dep-info on Linux. It is not
a general Rust parser, a reachability proof or a release check. Verify the
arms manually after restructuring them. A probe prints a handled refusal
as data, not a pass. These are offline inspection tools only.
