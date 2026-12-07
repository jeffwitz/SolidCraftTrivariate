# S3 integration: reception report (2026-12-07, final)

Briefs: owner's S3 integration brief (lots 1-6, decisions D-S3.1 to
D-S3.3) and the S3 closing brief (lots 0-6: qualification, UUID identity,
GUI reception, fallback cost, integration preparation, S4 specification).
Branch `claude/overnight-s3` (worktree `SolidCraftTrivariate-claude-p3`),
from `origin/main` `d470934` (unchanged, ancestor of the branch: fast
forward possible). Nothing pushed to `main`.

## 1. Commits of the closing brief

- `521f9a2` native feature identities claimed in the companion directory
  (LOT 2).
- `9799ed5` faster cell certificates, offset fits and split-edge STEP export
  (LOT 4; byte-identical results).
- `bc0a32f` flat sidecar names so the desktop host can write native
  revisions (defect found by the GUI reception, LOT 3).
- `54ad9b0` audit of saved documents against their sidecar revisions
  (LOT 1.3), S4 specification (LOT 6), tutorial screenshots, logs.

Earlier S3 commits: `072cfb8` (sidecar revisions), `6bc38d7` (plugin routed
to `edit_cap`), `fef4957`; lot 2 of the previous brief: `0455612`,
`0d584f1`, `85f65ca`, `f27e183`, `632d932`, `405a016`.

## 2. LOT 0: tasks left running

- The "full qualification sweep" was a waiter on an
  `edge_generality_sweep_full` run of 2026-12-04 in another worktree
  (`claude-edges`), killed then (SIGTERM after 127 min, no result); the
  waiter matched its own command line and never ended. Stopped.
- The desktop instance with a raised budget (`GUEST_MS=120000`) ran the
  package of 2026-12-06 (pre-S3 section rebuild); document not modified
  (`dirty: false`). Stopped with `kill <pid>`. The raised-budget diagnostic
  of the S3 fallback was redone headless (§6).

## 3. Native functions routed in the plugin

| Host action | Library call | Engine reported |
|---|---|---|
| Extrude (ring planner) | `NativeFeature::new`, first revision written | — |
| Fillet/chamfer of every edge of one cap contour | `NativeFeature::cap_edit` → `NativeHistory::push_with` / `replace_with` → `edit_cap` | `native_parent_edit`, or `section_rebuild` + `fallback_reason` after a proven fold or an inconclusive certificate (D-S3.2) |
| Same contour and cap again | replacement, later edits replayed natively | as above |
| Vertical edge fillet/chamfer | `NativeFeature::push_step` / `replace_step` | `section_rebuild`, `partition_change = section_changed` |

Payload: `edit_engine`, `partition_change`, `fallback_reason`, `treatment`,
`changed_parents`, `parents`, `unchanged_parents`, `approximation`,
`native_edits`, `section_steps`, `uuid`, `revision`, `identity`
(`kept` / `bound` / `duplicated`), `operand_schema`.

## 4. Sidecar and identity (D-S3.1, D-S3.3)

- Revision `native_feature_v1` at `companion/native-<uuid>-<sha256>.json`
  (flat: the desktop host writes only into existing folders and the plugin
  cannot create one; the nested `native/<uuid>/` layout failed in the GUI).
  Written once, read back before the reference is published, never
  overwritten.
- Reference in the STEP: `native_feature_ref_v1 {uuid, revision,
  host_feature}`. Load: digest, UUID, body digest, certificate context,
  every edit present, STEP equality with the import; no planner.
- Identity: the host gives the plugin no entropy and no document identity
  (WIT `commands` + `files`; the host's `clock` permission is not granted
  and was not changed). UUIDs are allocated by probing a seed-derived
  sequence and claiming the first free one (`native-<uuid>-identity.json`,
  `native_feature_identity_v1`): unique among the features of one companion
  directory, not claimed globally unique. The first revision precedes the
  host feature id, so the first edit binds the reference under a newly
  claimed UUID (`bound`); a reference bound to another feature is
  `duplicated`.
- SolidCraft tests (`scripts/headless_plugin/identity.py`,
  `final/identity.txt`): two independent documents from one recipe and
  timeline get distinct UUIDs; a pasted feature (unedited or edited) gets
  its own UUID on its first edit; a copied document and a moved/renamed
  copy are edited independently after save and reopen; after every edit,
  every existing revision file is byte-identical (hashed before/after): no
  edit of one document changes the definition, reference or revisions of
  another. Limitation kept explicit: copies of an *edited* document share
  the UUID (same lineage), without cross-modification.
- Orphan cleanup policy (future host tool): decision record, section
  "Implementation of D-S3.3".

## 5. SolidCraft reception

Package (`scripts/headless_plugin/build.sh`, shipped limits 10^11 fuel,
30 s): wasm `244dc83d...`, zip `6999e5cf...`, built from the plugin and
library code of `bc0a32f` (`54ad9b0` adds only the CLI audit command and a
refactor of the definition replay, not used by the plugin path).
Documents are copies (`doc0.sc` `2333dfc5...`, user design copy
`c9df2cd8...`), never the originals.

### Headless (`final/scenario-a.txt`, `scenario-b.txt`, `fallback.txt`)

| Step (scenario A) | Engine | Volume (mm3) | Wall s (S3 brief → now) |
|---|---|---|---|
| extrude 12 | — | 27213.579 | 3.2 → 2.2 |
| fillet 2 spline top | native_parent_edit | 27164.109 | 10.7 → 4.0 |
| chamfer 1 outline top | native_parent_edit | 27061.442 | 8.3 → 4.0 |
| replace fillet by 1.5 | native_parent_edit | 27083.424 | 14.9 → 5.5 |
| edit + undo/redo | host | 27083.424 → 27061.442 → 27083.424 | 15.3 → 5.9 |
| reopen + bottom chamfer 0.5 | native_parent_edit | 27076.440 | 14.5 → 5.5 |
| outline chamfer 6 | native_parent_edit | 23723.107 (= oracle) | 25.4 → 9.1 |
| fillet 20 on the 12 mm part | refused `native_cap_treatment_exceeds_layer` | unchanged | 4.0 → 1.5 |

Scenario B (chamfer first): every edit `native_parent_edit`, volumes as
before (outline chamfer 6: 23738.529 = oracle), 2.3-7.1 s per command.

### Desktop GUI (`final/gui-phase1.json`, `gui-phase2.json`, `docs/figures/s3-gui/`)

Isolated instance (`scripts/solidcraft_compact_desktop.py`, own profile and
companion, document copy), shipped limits, driven through its control
channel with the commands the ribbon issues (`select.set` then the plugin
entry, `edit.undo`, `file.save`); screenshots of the real window
(`import -window`). Not clicked by hand.

- Old `section_history_v1` import: refused, "delete the import and extrude
  again" (D7).
- Extrude native 27213.579; fillet 2 (4.9 s), chamfer 1 (4.6 s),
  replacement 1.5 (4.2 s), undo/redo (27061.442 / 27083.424), save; the
  application closed and restarted on the saved file: 27083.424 again;
  bottom chamfer 0.5 native (4.6 s, `identity: kept`), 27076.440; fillet 20
  refused with a notification, body unchanged; the six fillet faces
  selectable. All volumes equal the headless ones; the GUI document's
  revision is byte-identical to the headless A6 revision.
- Found and fixed: the first GUI write failed ("its folder does not
  exist"): the nested sidecar layout never worked in the desktop app
  (`bc0a32f`).
- Display: no knot line on the fillet or chamfer bands; the interfaces
  between ring-plan parents are host edges on the planar caps (one design
  face per parent region), visible as lines from the hole to the outline.
  The success engine indicator is not displayed by the window (only
  refusals are). The "faces turned over" warning sign is P5 (paused).

### Audit of saved documents (`final/audit/`)

`scripts/check_native_feature_document.py DOC --companion DIR --kernel CLI`
(CLI command `audit-native-feature`): embedded reference → revision file
with the referenced digest → kernel load (UUID, body digest, context) →
state rebuilt from the definition equals the stored body → stored body's
split-edge STEP equals the displayed import's STEP DATA. Passed on 14 saved
documents: A6 `8b930428...`, A7 `a7edd1d1...`, B6 `43653d20...`, B7
`5c13394d...`, F3 `e8495103...` and F4 `07466e25...` (with the reported
section rebuild), the identity documents (Ia2, Ic1, Ib1, Idup1 and Idupb1
with two native bodies each, Ia1c, Ia1b) and the GUI document
`0de96772...`. Refused as expected: a tampered revision (digest), a
missing revision, a tampered body (kernel).

## 6. Fallback cost (LOT 4)

Reference case: user design copy, sketch 3, chamfer 1 mm on the outline,
then spline fillet 2 mm (the native edit folds on the base partition,
exact witness).

| | Native code (library) | Plugin wall time |
|---|---|---|
| S3 package (`fef4957`), shipped limits | attempt 3.2 s + rebuild 5.9 s | refused at the 30 s guest limit |
| S3 package, raised budget (120 s, 10^12 fuel; diagnostic only) | same | 41.6 s, accepted, `section_rebuild` |
| final package, shipped limits | attempt 1.0 s + rebuild 3.0 s | **10.8 s, accepted, `section_rebuild`** |

Stage costs (`section_rebuild_stage_times`, `time_sidecar_and_step`,
`perf`): per plan variant, plan 40-100 ms and untreated certification
50-100 ms; a folded variant cost 1.8 s, 1.6 s of it in the fold proof;
certificates were 65 % of the time (exact subdivision with reduced
rationals, gcd bound), fits 28 % (basis recomputed in the inner loop); STEP
export 0.79 s (linear form of each curve recomputed per vertex in the
sewing); sidecar load and verification 70 ms; revision serialization and
digest 125 ms. Optimizations without any change of class or certificate:
integer subdivision with a common positive factor (sign tests only); basis
and normals computed once per sample; linear form once per curve. The
bodies of every step are byte-identical before and after (same body
digests in the old and new runs). Variant order and count unchanged; plugin
limits unchanged.

## 7. Native guarantees (LOT 1.2)

| Guarantee | Tests |
|---|---|
| Parents outside the support kept, data included | `native_cap_edits_keep_parents_outside_the_support`, `history_cap_edits_keep_parents_outside_their_support`, `native_histories_compose_replace_and_remove_edits` |
| Earlier exact refinements kept | same (refined witness parent), `host_faces_are_design_regions_under_knot_refinement` |
| Exact interface conformity | `protected_interfaces` assertions, `cap_treatments_edit_the_existing_parents` |
| New cells certified | `edit_cap` certificate on every edited cell; fold vs inconclusive: `native_features_report_section_rebuilds_after_folds` |
| Regions and selections after replacement | `treatment_histories_replay_replace_undo_and_reopen`, `host_face_pairs_resolve_corners_and_treatments`, GUI run |
| Native replay without planner | `native_features_persist_and_resume_native_edits`, `reopened_histories_replay_the_certified_body_exactly` |
| Atomic refusal | refused requests leave the input or history equal (same tests); plugin refusal in SolidCraft |

Corpora kept: 60 circular hole edits, two-hole outline case, three-fillet
vertex, and the generated spline corpus: **61 edits pass, 11 refused**
(`final/spline-corpus-refusals.txt`): 3 proven folds
(`native_cap_cell_folds`, exact negative Jacobian point: chamfers of cases
5, 17, 23), 6 inconclusive certificates (`native_cap_cell_inconclusive`:
fillets of the same cases; not a proof of fold), 2 integer-range refusals
(`native_cap_exceeds_native_integers`: case 10). In all 11 the section path
also leaves the base plan (the plugin would report a `section_rebuild`).
None counts as a pass. The earlier report's "63 / 9" was stale: `fef4957`
gives the same 61 / 11 (checked in a temporary worktree), so this brief
changed no outcome.

## 8. Integration checks on the candidate

Revision `54ad9b0` (clean tree), `CARGO_TARGET_DIR` private to the
worktree, receipts not cached (`VALIDATION_NO_CACHE=1`); log
`final/validation-54ad9b0.txt`.

| Command | Result | Time |
|---|---|---|
| `make check` (T2) | pass | 407 s |
| `CHECK_PLUGIN=1 make check-integration` | pass (plugin 47 tests) | 58 s |
| `make check-native-plugin-policy` | pass | 0 s |
| `make check-published-geometry` | **fails** in `check_gallery_geometry.py`: `bench_poly_seeded_convex_20`, model mismatch at `$.blocks`; identical failure on `origin/main` `d470934` built in a temporary worktree with the same environment: pre-existing | 99 s |
| remaining published-geometry steps (run by hand, `make` stops at the failure): `check_reference_geometry.py`, `replay_geometry_recipes.py` | pass (38 parity checks; 243/243 recipes) | 75 s + 42 s |
| T3 `section_patches`, `three_fillet_vertex`, `localized_cap_map_proof`, `bb_locality_diagnostic`, `native_nurbs_body_views` (release) | pass (41 + 1 + 2 + 1 + 9) | 97 s |
| T3 `make check-embedded-edges` | pass | 2005 s |
| T3 `vertical_edge_operation_sweep_full` | pass | 207 s |
| T3 `spline_stock_edge_sweep_full` | pass | 295 s |
| T3 `edge_generality_sweep_full` | pass, 24/24 bodies (`final/edge-generality-full.txt`) | 1206 s |

Not run: the other T3 campaigns of `make check-full` (cylinder IGA,
crossed bending, inherited corpus, THB, continuity, curved pocket fields,
`rational_through_stock`), which do not use the code changed by S3.

## 9. Integration in `main` (LOT 5)

- Ancestry: `origin/main` = `d470934` (fetched 2026-12-07), ancestor of
  the branch; the branch is a fast forward, nothing on `main` is
  overwritten. 24 commits including the final report commit
  (`git log d470934..claude/overnight-s3`).
- Worktree and branch clean after the final commit; temporary comparison
  worktrees removed.
- Production (`src/`, `plugins/*/src/`): 23 files, +3262 / -1022 (net
  about 2240 lines, above the 800-line guideline of AGENTS §7; most of it
  is the native editor `native_cap/` (split from one 819-line file),
  `native_history.rs`, `native_feature.rs`, `digest.rs`, the plugin route
  `section_edges.rs`). Splitting proposal if wanted: (1) native editor and
  history (`0455612`..`632d932`), (2) sidecar features, plugin route and
  identity (`072cfb8`, `6bc38d7`, `521f9a2`, `bc0a32f`), (3) performance
  and audit (`9799ed5`, `54ad9b0`).
- Formats: new `native_feature_v1` (sidecar revision),
  `native_feature_ref_v1` (STEP reference), `native_feature_identity_v1`
  (identity claim); decision record approved (D-S3.1 to D-S3.3) plus the
  implementation notes awaiting review (flat names, claims, binding on
  first edit). The plugin no longer reads `section_history_v1` imports
  (D7): it refuses them with "delete the import and extrude again" (tested
  in the GUI); the library keeps `section_history_v1` as the section
  definition inside the revision.
- Tests: `tests/section_patches.rs` (+1813), `tests/three_fillet_vertex.rs`.
  Scripts: `scripts/headless_plugin/` (build, acceptance, fallback,
  identity), `scripts/check_native_feature_document.py`, kernel figures.
- Docs: decision, contract, plans (S4), tutorials with screenshots,
  STATUS, this report and its logs.
- Remaining limitations: engine indicator not shown by the desktop window
  on success; parent interfaces shown as host edges on planar caps; P5
  warning; UUIDs unique per companion folder only, copies of an edited
  document share a lineage; rational non-circular curves; partial
  contours; 6 inconclusive certificates in the spline corpus.
- Merge, executed 2026-12-07 on the owner's authorization (integration
  brief "Intégration de S3 et lancement de S4"): after `git fetch`,
  `origin/main` = `d470934` and `origin/claude/overnight-s3` = `9ce6c21`,
  ancestry checked, worktree clean; `git push origin
  9ce6c21b9e825570898dedf296f4570b4437f1ab:refs/heads/main` (fast
  forward, no force, no history rewrite); afterwards `origin/main` =
  `9ce6c21`, the qualified revision itself (code `54ad9b0`, last commit
  documentation only), so the T3 campaigns were not rerun.
- **PR size exception (owner decision).** The production diff (net about
  2240 lines) exceeds the 800-line guideline of AGENTS §7. The owner
  authorized one fast-forward integration instead of the 3-PR split above,
  because the integrated result was qualified as one revision and a
  retroactive split would lose that identity and need new validations.
- `git diff --check d470934..9ce6c21`: source, tests, scripts, Makefile and
  Markdown are clean. It reports trailing whitespace only inside the
  matplotlib-generated SVG path data of the five `docs/figures/kernel/`
  figures and a blank last line in two verbatim test logs
  (`final/edge-generality-full.txt`, `final/spline-corpus-refusals.txt`);
  generator output and logs are kept as produced.
- Documents with `section_history_v1` imports are re-extruded (D7).
