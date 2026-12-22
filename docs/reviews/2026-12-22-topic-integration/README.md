# What did the GitHub cleanup leave outside main?

Capability · Repository review, 2026-12-22. Snapshot **`5217ede2`**, through
PR #298. This is a history and source audit, not a new geometry test.

**Every merged PR was accounted for.** Of 291 closed PRs, 244 were marked
merged. All 244 integration commits are ancestors of the snapshot. For 239,
the original PR head is also an ancestor. For #196, #197, #198, #207 and
#271, merging the recorded head into the integration commit's first parent
reproduced its exact Git tree. Of the 47 closed without a GitHub merge,
42 heads are ancestors too. The five exceptions are #1 and #30–#33 below.
This proves historical inclusion, not that no later edit changed behavior.

**389 retired topics are not 389 missing features.** 333 tips are ancestors,
five have the identical merge trees above, and 18 have matching changes on
`main` for every divergent commit (subject, paths, modes, before/after blob
IDs, without rename detection). This leaves **33 tips** listed below.
Several are successive drafts. The 249 commits outside `main` include
rewritten histories and experiments, not just missing functionality.

For what was subsequently integrated, see the [recovery guide](recovery.md).
The table below retains the original snapshot.

## Six implementation questions (eight tips)

| Archived work | What is different from the snapshot? | What to keep |
|---|---|---|
| Cylinder contact [`a5c5b722`][a5c5b722] | `circular_crossing_rails` lifts two synchronized curved rails exactly under a polynomial-square condition. The [rectangular cut](../../capabilities/rectangular-cut-crossing-circular-pocket.md) and [graph crossings](../../capabilities/graph-crossings.md) have different admission rules. | Preserve the curve oracle and refusal. The branch does **not** close the swept sectors across the pocket floor or certify their volumes. |
| Bore lineage [`248f694d`][248f694d] | `src/face_profile_lineage.rs` already handles rational profiles. The separate `polygon_circular_bores_v2` operation/entity-ID input is absent. | Check persistence of individual bore selections under edits in the current API before proposing any format. |
| G+Smo [`0bb73ff6`][0bb73ff6] | `src/gismo_export.rs` exports persistent parents; its multipatch route refuses partial interfaces. The candidate separately packages a temporary conforming view. The [common mechanical driver](../../capabilities/common-mechanical-preparation.md) exists. | Retain geometry-transfer tests and the FieldCraft evidence (Rust/G+Smo through h2; Rust-only h3). Not a qualified new solver or CLI mode. |
| One-parent cap #30–#32 [`a6088c49`][a6088c49] [`8fe27f69`][8fe27f69] [`46adee2a`][46adee2a] | Explicitly retired. `tests/edge_request_preflight.rs` covers rectangular rims, opposite ends and a single opposite edge. The archived path preserved one parent but the fillet had a singular cap. | Use the [construction review](../../plans/2026-12-04-edge-construction-map.md) and replacement tests to compare parent counts, volume, replay and regularity. Do not equate blocks with persistent parents. |
| Swept-edge prototype [`7b9e4f97`][7b9e4f97] | The dedicated `treat_nurbs_sweep_edge` constructor is absent. Its variable frame used samples; the complete bracket edit was refused. | Preserve examples for the current [embedded path](../../capabilities/embedded-edge-treatments.md), not the old tolerances. |
| Side-pocket backing [`290361f3`][290361f3] | `recess_side_layer` provided end ramps and changed collapsed-side handling, not a complete pocket. | Keep as a witness for the [treated side problem](../../blockers/2026-12-03-spline-pocket-on-treated-side.md), not as a validation shortcut. |

## Separate studies and probes (eight tips)

- [`ac169e18`][ac169e18] [`673a1f76`][673a1f76]: Cartesian control, reference sensitivity and platen
  residual maps. Keep the failed restricted-energy check; no solver change.
- [`8f318a22`][8f318a22] [`c6ab7759`][c6ab7759]: stopped FieldCraft pilot and a separate blind-pocket
  IGA witness. The [compact-pocket study](../../results/compact-pocket-native-stiffness.md)
  is distinct. Do not substitute one result for the other.
- [`b87801d9`][b87801d9]: D10 headless timings and optional command profiling, not the
  through-cut fallback itself. [`f193e634`][f193e634]: locality and mixed-fill planning,
  not a working filler.
- [`f6976722`][f6976722] [`a0d0a3d5`][a0d0a3d5]: SolidCraft 0.52 identity and extra record probes
  (cone, torus, sphere), not general host support.

## Other checkpoints (seventeen tips)

The references here identify counterpart code or evidence, **not** proof
that every draft is equivalent. Do not merge these old trees wholesale.

- [`be9fc886`][be9fc886] [`af6a3bf6`][af6a3bf6] [`40ef2ddc`][40ef2ddc]: see `tests/cap_face_export.rs`, the
  [D10 review](../2026-12-08-s4-d10/README.md) and the nonstar subregion
  path in `src/section_patches/through_cut/mod.rs` (#35).
- [`2b3a9755`][2b3a9755]: a failed fixed-knot variant; see `src/nurbs_fold_edit/profile.rs`
  and `vertical_edge_operation_sweep_t2`. [`b11a7a54`][b11a7a54]: the treated spline
  regression is in `tests/references/treated_profile_cut.rs`.
- [`6ed17dbf`][6ed17dbf] [`35cab564`][35cab564] [`637239d2`][637239d2] [`7f17e712`][7f17e712]: fallback, skewed stock and
  connected-pocket evidence. See `tests/blind_pocket.rs`,
  `tests/connected_blind_pocket.rs` and the [pocket review](../2026-12-09-s4-4-pocket-closeout/README.md).
- [`464819fb`][464819fb] [`f7ddfb79`][f7ddfb79]: old adapter gap and history proposal. See
  `tests/pocket_opening_rim.rs` and `tests/native_blind_pocket_history.rs`.
- [`9df3ff46`][9df3ff46] [`02df342a`][02df342a]: `edit_cap_compact_auto` and the bounded contact
  regressions in `tests/transverse_profile_cut.rs` exist on `main`.
- [`b19c2db2`][b19c2db2] (#1), [`aae962b1`][aae962b1] (#33), [`ee361dcf`][ee361dcf] and [`b907a79f`][b907a79f]: manual,
  workflow and test variants, and a generated HTML preview. The preview
  is not a source tree; its apparent source deletions are not lost code.

## Inspect without restoring a branch

The [archived index](https://github.com/jeffwitz/SolidCraftTrivariate/blob/archive-branches-20261222/branches.tsv)
contains the original names and full IDs. Fetch the tag, not a branch by
its retired name. Never merge the index commit. For example:

```sh
git fetch origin tag archive-branches-20261222
git log --oneline 5217ede2..a5c5b722
git diff --stat 5217ede2...a5c5b722
git show a5c5b722:docs/capabilities/crossing-curved-rail-contact.md
```

Compare against the merge base first: comparing an old tip directly to the
current tree would also show all intervening work on `main`. The index does
not include local-only work or uncommitted changes.

[a5c5b722]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/a5c5b722a8676ee03c10627ba9d277ff4306f797 "luna/transverse-curved-rail-events"
[248f694d]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/248f694d84908857ec6d04a69d4eb41b593abcbe "codex/design-brep-profile-lineage"
[0bb73ff6]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/0bb73ff6f77a67f2b8d3e4c2773b42c42cc69544 "luna/gismo-elasticity-interoperability"
[a6088c49]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/a6088c49597a5a7310e97989c84b9b8d7aeda47b "luna/native-cap-perimeter"
[8fe27f69]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/8fe27f69f8df4897c59b6fee3e3fdebe2fb742b4 "luna/native-cap-perimeter-ribbon"
[46adee2a]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/46adee2a688fa5aa51c7ab3be1672dab72dbffb6 "luna/native-single-opposite-cap"
[7b9e4f97]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/7b9e4f97736e3bd528c261a7dafb9d632a080cba "codex/parametric-nurbs-edge-treatment"
[290361f3]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/290361f30b69bdc4efe1d67a56d4024478b699c9 "luna/wip-side-pocket-backing"
[ac169e18]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/ac169e189314faebbf7a699778ad2d84aede31f1 "claim/cartesian-band-control"
[673a1f76]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/673a1f7652ac7b3a5784256213de33660913eaa8 "claim/platen-residual-map"
[8f318a22]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/8f318a22a5bc762a60ba7de566123dfbc8cd2ce3 "claim/gismo-fieldcraft-frozen-pilot"
[c6ab7759]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/c6ab7759122ac55cd45cb7318f47932ebf02401e "luna/night-pocket-iga"
[b87801d9]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/b87801d92d0f715d06b45680df0316ccadb54d55 "claim/d10-runtime-diagnostic"
[f193e634]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/f193e6343cd6d46853a4ffdb950d67b5a3b6ec1c "capability/locality-plan"
[f6976722]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/f69767227e6ff1d71f08b9ff91bb3a9e803fc59b "codex/design-brep-r2-identity"
[a0d0a3d5]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/a0d0a3d5066f6c0591db39aff831698f12c8dcdd "codex/design-brep-records-r19"
[be9fc886]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/be9fc886c27843757506377b5c30b43965a60132 "claude/cap-face-export"
[af6a3bf6]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/af6a3bf66ed5e373febe18cc2d922382394ddebc "claude/s4-d10-fallback"
[40ef2ddc]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/40ef2ddcb94e242a3f5eeb19b5f557264ad13034 "claude/s4-nonstar-ring"
[2b3a9755]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/2b3a975582b03050a932d80605ede0f0537bad3b "codex/fix-reentrant-chamfer"
[b11a7a54]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/b11a7a54bc327993b01579b2da2842dfb38e682d "codex/native-treated-spline-cut"
[6ed17dbf]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/6ed17dbf331d724ac32169317e312bd7b22c2bf8 "codex/pocket-fallback-regression"
[35cab564]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/35cab564ce017b82b1ad389b6b9559d51997a3ed "codex/quadrilateral-blind-pocket-generator"
[637239d2]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/637239d2390f7866a8dbf14b13af6ea05925b553 "codex/night-pocket-campaign-review"
[7f17e712]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/7f17e712e56bcf72380beb794311bbbd04191ba7 "luna/connected-compact-pocket"
[464819fb]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/464819fb4e94fc5de597599470ffa9a5de862e78 "luna/night-pocket-rim-treatment"
[f7ddfb79]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/f7ddfb791d45596dea67f811558fb364257a1c5c "luna/propose-blind-pocket-native-history"
[9df3ff46]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/9df3ff46b61ff6f697f933e0d1a0e32d493fa8c8 "luna/s43-band-selector"
[02df342a]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/02df342a90d974dc5e6f99ea5ddb76573cd4e9f8 "luna/transverse-profile-local-approx"
[b19c2db2]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/b19c2db2ffb8b8e1ded4bc5b9ed0e14d11af7b17 "codex/kernel-construction-guide"
[aae962b1]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/aae962b1292d801906e0c8140ca92625445aa415 "codex/p3-housekeeping"
[ee361dcf]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/ee361dcf28bbba06ad122a8e9bf75161990b70e0 "docs/native-cad-overview"
[b907a79f]: https://github.com/jeffwitz/SolidCraftTrivariate/tree/b907a79ffeba005e672b47c701123e548f5760d8 "docs/native-cad-html-preview"
