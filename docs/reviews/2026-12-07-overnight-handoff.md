# Overnight handoff, 2026-12-06/07

Mission: `docs/plans/2026-12-06-embedded-cap-contract.md` plus the
overnight brief relayed by the owner (lots 0-5). Nothing was pushed to
`main`.

## Branches and commits

- `claude/overnight-s3` (worktree `SolidCraftTrivariate-claude-p3`), from
  `main` `d470934`:
  - `ad39960` exact sphere and tangency proof of the three-fillet vertex;
    corner preselection with turning resolution; 3D homothety test.
  - `9dc5f02` cap edits report whether they stay on the base plan
    (`edit_kind` in the plugin); blocker note on plan pinning.
  - `90eed09` merge of the documentation branch.
  - `27fc38c` trusted replay of accepted section histories (plan variant
    recorded, no re-certification when a saved history is reopened).
  - the final documentation commit (tutorials, acceptance logs and
    scripts, this handoff, STATUS and contract updates).
- `claude/overnight-docs` (worktree `SolidCraftTrivariate-claude-docs`,
  written by a documentation subagent, merged into `claude/overnight-s3`):
  `943c7a6` figures, `23aff45` kernel history, `d9b618f` mathematics,
  `932fc4c` link from `docs/architecture.md`.

## What was added

| Lot | Result |
|---|---|
| 0 Documentation | `docs/architecture/kernel-history.md`, `docs/math/constructions.md`, 5 SVG figures in `docs/figures/kernel/` from `scripts/figures/` (4 drawn from bodies built by the current code). Numbers recomputed on `d470934` (gen12: 8 parents, 11 spans, 108 controls; corpus 8-334 controls). |
| 1 Three-fillet vertex | `tests/three_fillet_vertex.rs`: every cap fillet face is exactly the corner sphere or a straight-edge cylinder (Bernstein identities on the real controls, r = 1 and 2), tangency seams to the three cylinders exact. Corner preselection uses the turning resolution and the junction preference. 3D homothety (x2, volume x8). |
| 2 Native curves in `edit_cap` | **Not done.** `edit_cap` (body-only operator) still admits straight contours only. The plugin path uses the section history (planner for the base feature, local cap edits on its parents). |
| 3 History and plugin | Edits report `embedded` / `repartitioned`; saved histories record their plan variant and are replayed without re-certification (one certified state per command instead of two). Full SolidCraft acceptance path executed headless with the shipped limits (below). `section_history_v2` as a list of native edits on a stored body is not implemented (see open items). |
| 4 User documentation | `docs/tutorials/solidcraft-2.5d-trivariate.md` (from the executed runs, no fabricated screenshots), `docs/tutorials/kernel-development.md`. |
| 5 Reserve | Not started, except cost measurements (below). |

## SolidCraft acceptance (headless, shipped limits 10^11 fuel, 30 s)

Driver: `scripts/headless_plugin/acceptance.py` (isolated profile; copies of
the owner's spline-hole document, never the original). Logs:
`docs/reviews/2026-12-07-overnight-acceptance/`.

Fillet first (wall time per command, including load and install):

1. extrude: 27213.579 mm3, 12 faces (4.0 s)
2. fillet 2 mm on the spline top: embedded, 27164.109 (16.5 s)
3. chamfer 1 mm on the outline top (reopened): embedded, 27061.442 =
   removed 102.667 exact (24.4 s)
4. replace the fillet by 1.5 mm: `replaced`, embedded, 27083.424 (24.5 s)
5. undo / redo: 27083.424 -> 27061.442 -> 27083.424 (24.8 s)
6. reopen, bottom chamfer 0.5 mm on the spline: embedded, 27076.440
   (31.3 s wall; before the trusted replay this step hit the 30 s guest
   limit)
7. chamfer 6 mm on the outline: hit the 30 s guest limit (no kernel
   refusal message), body unchanged.
   A clearly invalid request (fillet 20 mm on a 12 mm part) is refused in
   13.9 s with `cap_treatment_exceeds_height`, nothing saved, body
   unchanged.

Chamfer first (1.5 mm outline, then 1 mm spline fillet, replacement by
1.125 mm, undo/redo, reopen + bottom chamfer, chamfer 6 mm): every step
accepted and embedded (chamfer 6 mm is admissible with a 1 mm spline
fillet).

Not exercised: the desktop GUI itself (the running instance belonged to
the owner's session), the three-fillet vertex in the plugin.

## Tests run on the final state

`cargo test --profile iter --locked --offline --test section_patches`
(32 passed, diagnostics ignored), `--test three_fillet_vertex` (1),
`--test localized_cap_map_proof` (2), `--test bb_locality_diagnostic` (1),
`--lib` (454), plugin tests (47). `make check` was not run (integration
gate for the owner's merge).

## Parents changed and protected

Two square holes: a cap treatment of one hole leaves every parent that
does not touch it byte-identical to the base body
(`history_cap_edits_keep_parents_outside_their_support`). The owner's part
has 4 parents, each touching both contours: all are in every support.

## Open items and refusals (ordered)

1. **Cost.** Commands take 15-31 s wall in the plugin. A request near the
   admissible limit times out instead of being refused (the kernel tries
   every plan variant, up to 12). The owner's mixed case (chamfer 1 mm +
   fillet 2 mm) is saved by plan variant 2 (diagnostic
   `print_owner_plan_variant`), so a bound such as "base plan plus three
   fallbacks" would keep it while bounding refusals; not introduced, since
   it silently narrows the admitted class (owner decision). Next levers: stop after the base plan and one
   fallback for refusals, keep the product weight only where a fillet
   acts, avoid the operand-check rebuild when the import's STEP can be
   verified otherwise (needs a persistence decision, D3).
2. **Plan pinning (decision A)** still refuses the owner's mixed case on
   the base plan: `docs/blockers/2026-12-07-base-plan-pinning.md`. Edits
   needing another plan are reported `repartitioned`.
3. **S3 native operator on curves** (`edit_cap` for arcs and splines from a
   stored body without its recipe) and a `section_history_v2` of native
   edits on a stored body: not started tonight. D3 (native model in a
   sidecar, a reference in the STEP) is not yet reconciled with the
   current embedding of the history in the STEP; a decision is needed
   before changing the storage.
4. Lot C: partial cap contours (only the edges at one vertex), the equal
   chamfer vertex, `a > R`.
5. Paused by the owner: large facing treatments in one block (needs
   reparametrization); P5 writer orientation.

## Resuming

Read `AGENTS.md`, `docs/STATUS.md`, the contract and this file. The plugin
package of this branch is built by the steps in
`scripts/headless_plugin/acceptance.py`'s docstring (stage, then
`scripts/package_solidcraft_plugin.py` without limit overrides).
