# S3 integration: reception report (2026-12-07)

Brief: owner's S3 integration brief (lots 1-6), decisions D-S3.1 to D-S3.3
(`docs/decisions/2026-12-07-native-history-storage.md`). Branch
`claude/overnight-s3` (worktree `SolidCraftTrivariate-claude-p3`), from
`main` `d470934`. Nothing pushed to `main`.

## 1. Commits (this brief)

- `072cfb8` persistent native features with immutable sidecar revisions
  (LOT 1; intrinsic side data; S2 regions record their cap side).
- the following commit: plugin routed to the native editor, early layer
  check, fit memo, headless build/fallback scripts, these logs, S4
  specification, documentation (LOTS 2-6).

Earlier commits of the branch (lot 2 of the previous brief): `0455612`
arcs, `0d584f1` splines, `85f65ca` native history, `f27e183` one-cap
composition and fold proofs, `632d932` reporting and replay digest,
`405a016` storage proposal.

## 2. Native functions routed in the plugin

`plugins/solidcraft-trivariate/src/section_edges.rs` now drives
`section_patches::NativeFeature`:

| Host action | Library call | Engine reported |
|---|---|---|
| Extrude (ring planner) | `NativeFeature::new` (one planner build), first revision written | — |
| Fillet/chamfer of every edge of one cap contour | `NativeFeature::cap_edit` → `NativeHistory::push_with` / `replace_with` → `edit_cap` | `native_parent_edit`, or `section_rebuild` with `fallback_reason` after a proven fold or an inconclusive certificate (D-S3.2) |
| Same contour and cap again | replacement of that native edit, later edits replayed natively | as above |
| Vertical edge fillet/chamfer | `NativeFeature::push_step` / `replace_step`: section changed, base replanned, native edits replayed | `section_rebuild`, `partition_change = section_changed` |

Payload fields: `edit_engine`, `partition_change`, `fallback_reason`,
`treatment`, `changed_parents`, `parents`, `unchanged_parents`,
`approximation` (method, bound), `native_edits`, `section_steps`, `uuid`,
`revision`, `identity` (`kept` / `duplicated`), `operand_schema`
(`native_feature_ref_v1`).

## 3. Sidecar

- Revision `native_feature_v1` (JSON): `uuid`, `section` (recipe and
  vertical steps), `edits` (wall feature, cap, operation, engine with plan
  variant and reason for rebuilds, changed parents), `body` (materialized
  `NurbsBody`), `body_digest` (SHA-256), `context` (kernel version,
  certificate method and depth, `APPROX`, `QUANTUM`).
- Stored at `companion/native/<uuid>/<sha256 of the revision>.json`,
  written once and read back before it is referenced; never overwritten.
- Host STEP: the body's split-edge STEP with the embedded reference
  `native_feature_ref_v1 {uuid, revision, host_feature}`.
- Loading checks: reference syntax, revision digest, UUID, body digest,
  context (a different context rebuilds and certifies from the
  definition), every recorded edit present on the stored body, STEP of the
  stored body identical to the import's. No planner on load.
- Identity: UUID derived from the definition and the host timeline at
  insertion. A reference bound to another host feature is duplicated on
  its first edit. Note: two documents extruded identically from the same
  timeline get the same UUID; their revision chains never overwrite each
  other (content addressed), so this is harmless; a host entropy source
  would make UUIDs unique.
- Orphans: revisions are never deleted by the plugin (its grant cannot
  list or delete); 16 revisions after the runs below.

## 4. SolidCraft scenarios (headless, shipped limits 10^11 fuel, 30 s)

Package built by `scripts/headless_plugin/build.sh` (wasm
`ae819eb4...`, zip `e38c501e...`); documents are copies (`doc0.sc`
`2333dfc5...`, the user design copy `c9df2cd8...`), never the originals.

Scenario A (`scenario-a-fillet-first.json`, `acceptance.py WS A fillet-first`):

| Step | Engine | Partition | Volume (mm3) | Wall s |
|---|---|---|---|---|
| extrude 12 | — | — | 27213.579 | 3.2 |
| fillet 2 spline top | native_parent_edit | unchanged | 27164.109 | 10.7 |
| chamfer 1 outline top | native_parent_edit | unchanged | 27061.442 (exact −102.667) | 8.3 |
| replace fillet by 1.5 | native_parent_edit (replaced) | unchanged | 27083.424 | 14.9 |
| undo / redo | host | — | 27083.424 → 27061.442 → 27083.424 | 15.3 |
| reopen + bottom chamfer 0.5 spline | native_parent_edit | unchanged | 27076.440 | 14.5 |
| outline chamfer 6 (replaces 1) | native_parent_edit (replaced) | unchanged | 23723.107 (= oracle) | 25.4 |

Scenario B (`scenario-b-chamfer-first.json`): chamfer 1.5 outline (3.9 s),
fillet 1 spline (10.4 s), replace chamfer by 1.125 (11.7 s), undo/redo,
reopen + bottom chamfer (14.5 s), outline chamfer 6 (19.8 s, volume
23738.529 = oracle): every edit `native_parent_edit`, partition unchanged.
Fillet 20 mm on the 12 mm part: refused `native_cap_treatment_exceeds_layer`
in 4.0 s, body unchanged. Missing sidecar revision: refused with its path,
document unchanged.

All volumes equal those of the previous section-rebuild runs (S2), now
produced by editing the stored parents.

Fallback (`fallback-owner-design.json`, the user design copy, sketch 3):
chamfer 1 outline native (3.2 s); fillet 2 spline: the native edit folds
(exact witness), the reported section rebuild (variant 2) needs ~3.2 s +
6 s native-code time and exceeds the 30 s guest limit in the plugin; the
host refuses atomically ("used all 30,000 ms of guest time"), nothing is
saved. The library path is tested (`native_features_report_section_rebuilds_after_folds`).

## 5. Tests

`cargo test --profile iter --locked --offline --test section_patches`
(40 passed), `--lib` (455), plugin (47), `three_fillet_vertex`,
`localized_cap_map_proof`, `bb_locality_diagnostic`. New:
`native_features_persist_and_resume_native_edits`,
`native_features_report_section_rebuilds_after_folds`. Kept: 60 circular
hole edits, 63 generated spline edits (9 consistent refusals), exact arc
check, three-fillet sphere, transformations. `make check` and the T3
campaign were not run (integration gate).

## 6. Performance (wall time per plugin command, incl. load and install)

| Step | Section rebuild (overnight) | Native (now) |
|---|---|---|
| fillet 2 spline | 16.5 | 10.7 |
| chamfer 1 outline | 24.4 | 8.3 |
| replacement | 24.5 | 14.9 |
| undo/redo | 24.8 | 15.3 |
| reopen + edit | 31.3 | 14.5 |
| outline chamfer 6 | timeout (30 s) | 25.4 accepted |

Sources of the remaining cost: certified spline fits (1.5 s native code for
a 2 mm fillet, degrees up to 11), 3D certificates of the edited cells, the
operand check (STEP export of the stored body), and in a replacement the
replay of later edits from a base rebuilt by the planner (intermediate
states are not stored).

## 7. Fallbacks and limits

- Reported rebuild after a fold can exceed the guest limit (above);
  refusal is atomic and identifiable by the host message; the guest has no
  clock (`wasm32-unknown-unknown`) to stop earlier.
- Rational non-circular curves: not admitted natively.
- Partial cap contours: refused.
- Desktop GUI: not exercised (the running instance belongs to the owner's
  session); headless only.

## 8. S4 preparation

`docs/plans/2026-12-07-s4-features-after-treatments.md`.

## 9. Integration in `main`

On the owner's request: review `git log d470934..claude/overnight-s3`,
run `make check` and `make check-published-geometry` (T2/T3), then merge;
existing documents with `section_history_v1` imports must be re-extruded
(D7).
