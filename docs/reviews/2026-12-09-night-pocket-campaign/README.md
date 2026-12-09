# Night campaign checkpoint: compact native pockets

This report tracks independent review branches from the same published
baseline. It does not claim that any candidate is already integrated in
`main`, and it is not a general mechanical claim.

## Git state

- Published `main` stayed at `4b18dac7d505254195e0f63120e79c419f67c7e6`.
- No source, documentation or model writes were made in the user's existing
  dirty worktree. Edits and test artifacts for this checkpoint are isolated
  in dedicated `/tmp` worktrees.
- Every candidate below is a pushed review branch; none was merged into
  `main`.

## Candidate work and evidence

### Compact circular blind pocket

Branch [`luna/compact-blind-pocket`](https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/compact-blind-pocket), code tested at `55bd84f8614cc22c0292f1fee6e96d6064b6adbd`, documentation tip `d09ac04debcff99c53f1718bdb0d62dafe093b87`.

- Five persistent parents are the default when the one-patch rational Coons
  fill is certified; the nine-parent construction remains an explicit
  automatic fallback for allowed candidate-specific failures.
- Two active generated families passed: 50 centered rigid-motion/scale cases
  and 50 varied-center/radius/depth cases. The full `blind_pocket` target
  passed 5 tests, 3 ignored. The three ignored tests were the bounded fallback
  search and two artifact writers.
- Exact command on the tested code tree:

  ```bash
  env CARGO_TARGET_DIR=/tmp/sct-compact-blind-pocket/target /usr/bin/time -p rtk cargo test --profile iter --locked --offline --test blind_pocket
  ```

  Result: 5 passed, 3 ignored; 3.05 s test runtime, 184.12 s wall including a
  cold build. This command and provenance are recorded in the capability
  specification. A bounded search found one valid regular fallback witness.
- A test-only follow-up branch [`codex/pocket-fallback-regression`](https://github.com/jeffwitz/SolidCraftTrivariate/tree/codex/pocket-fallback-regression)
  at `6ed17dbf331d724ac32169317e312bd7b22c2bf8`, based on `d09ac04`, records
  a deterministic fallback seed (`0x29a0b9fb2aff5848`, case 19) and
  strengthens the existing active fallback regression by requiring exact
  equality with a separately forced `RegularOnly` construction. Its focused
  test passed 1/1 (0.91 s test time; 2.66 s warm wall), formatting and diff
  checks passed. A read-only review confirmed the seed matches deterministic
  search case 19, all existing assertions remain, and the new equality check
  is a meaningful strengthening. It changes no production code.
- A separate static review of the Coons construction, its certificates and
  fallback classification found no blocker. It also noted that independent
  volume validation remains limited to one FreeCAD/OCCT witness; generated
  corpus tests primarily check construction structure and interfaces.
- A separate test-only follow-up branch,
  [`codex/quadrilateral-blind-pocket-generator`](https://github.com/jeffwitz/SolidCraftTrivariate/tree/codex/quadrilateral-blind-pocket-generator),
  is based on `d09ac04` and is at `35cab564ce017b82b1ad389b6b9559d51997a3ed`.
  It adds 50 seeded strictly convex, non-rectangular quadrilateral prisms
  varying shear/skew, scale, translation, exact right-handed frame
  permutations, entry side and depth. Every case requires `CompactCoons`, five
  parents, exact structural/interface-orientation audits and an unchanged
  source. Fifty paired near-miss requests must return
  `through_cut_crosses_parent_boundary` atomically. The generator uses exact
  rational clearance bounds; it has no independent per-case volume oracle.
  No production file changes.

  Exact focused command rerun on the final code tree:

  ```bash
  env CARGO_TARGET_DIR=/tmp/sct-compact-blind-pocket/target rtk cargo test --profile iter --locked --offline --test blind_pocket
  ```

  Result: 6 passed, 3 ignored; 3.55 s test time. `cargo fmt --all -- --check`
  and `git diff --check` passed. The first cold compile attempt exposed two
  missing test-only rational helper references; both were fixed before the
  successful run. No full qualification or generated-family volume audit was
  run.
- A Rust-generated compact STEP witness was imported independently by FreeCAD
  26.3/OCCT as one valid closed solid. The analytic volume discrepancy was
  `1.295e-7` relative on that one witness only.
- NativeHistory, sidecar persistence, plugin routing and general IGA
  admissibility remain outside this branch's claims.

### Connected blind pocket

Branch [`luna/connected-compact-pocket`](https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/connected-compact-pocket), combined code tree tested at `f4a702bc9d52f8fe4ea618701665ef5708031fee`; documentation-only tip `7f17e712e56bcf72380beb794311bbbd04191ba7`. The merge commit has the connected branch as first parent and the current compact branch at `d09ac04` as second parent.

- The public kernel function is `section_patches::blind_pocket_in_connected_body`.
- Tests exercise 50 generated two-parent cases, a multi-neighbor reversed-map
  witness, a nonzero-index target used as the second side of two interfaces,
  a connected compact-storage fallback to `RegularNine`, and atomic near
  misses. Neighbor volumes and interface maps remain exact.
- On the merged code tree, the combined command was:

  ```bash
  /usr/bin/time -p env CARGO_TARGET_DIR=/tmp/sct-cargo-connected-compact rtk cargo test --profile iter --locked --offline --test blind_pocket --test connected_blind_pocket -- --nocapture
  ```

  Result: `blind_pocket` 5 passed/3 ignored (3.14 s test time),
  `connected_blind_pocket` 5 passed/0 ignored (2.75 s test time), total wall
  100.17 s including a 94 s incremental library rebuild. Formatting and diff
  checks passed. The later `7f17e71` commit only corrects documentation and
  project status; these tests were not rerun after that documentation-only
  change.
- The connected fallback case returns ten parents for a two-parent source
  (`N+8`), preserves the exact neighbor and interface, and leaves refusals
  atomic. Opposite-cap interfaces remain explicitly unsupported.
- A graph-first read-only review found two independent axial-cap assumptions.
  The connected adapter rejects `BoundaryRegion.axis == 2`; the standalone
  pocket builder also assumes one full-unit-square opposite-cap boundary and
  clones it to the central fill parents. `VolumeInterface` currently pairs
  axis-aligned rectangular parameter domains, while the pocket creates disk
  and annular-sector cap regions. Removing the guard alone would not represent
  the required curved trim or preserve exact side coverage. The smallest safe
  next class is an exact rectangular cap patch wholly within one unchanged
  ring-sector map, disjoint from the pocket disk and not crossing a sector
  seam. No code or tests were changed for this review.
- This is a kernel API candidate, not a plugin or history capability.

### S4.3 compact cap-band selector

Branch [`luna/s43-band-selector`](https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/s43-band-selector) at `9df3ff46b61ff6f697f933e0d1a0e32d493fa8c8`.

- A finite opt-in selector tried four normalized candidate bands in ascending
  order; it selected the first certified result without a monotonicity
  assumption. It does not alter editor/plugin defaults or persistence.
- The focused test passed 1/1, 182.00 s cold wall including compilation and
  6.47 s warm. The seeded T3 test passed 50/50 poses in 166.09 s.
- The complete target was subsequently run on `9df3ff4`:

  ```bash
  rtk cargo test --profile iter --locked --offline --test s43_compact_field
  ```

  Result: 3 passed, 5 ignored; 57.32 s active test time and 258.74 s cold
  command wall. The 50-pose generated case was run separately. Formatting and
  diff checks passed. `make check-integration` and plugin/history integration
  were not run.

### IGA analysis of compact and regular fills

Branch [`luna/night-pocket-iga`](https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/night-pocket-iga), final report tip `c6ab7759122ac55cd45cb7318f47932ebf02401e`; measurement code `c48d97d05662bfbdd0aa68bdd52416b6b3bdaed5`.

- The Rust-generated compact (5 parent) and regular (9 parent) body JSON
  hashes are recorded in the frozen protocol. The owner-provided Python
  benchmark archive was not present in the accessible workspace; the adapter
  consumes the actual Rust body controls and knots instead of rebuilding a
  separate Python geometry.
- Frozen M1 affine patch tests pass for both bodies at q12/refinement 1. Errors
  were at floating-point roundoff; residual and force balance passed the
  preregistered gates.
- Frozen M3 mechanical loading passed for both bodies through refinement 6.
  At level 2, compact compliance q8-to-q12 change was `8.768e-6`; the
  level-6 q12 compliance difference between compact and regular was
  `9.363e-5`. Maximum free residual and global force imbalance were
  `2.71e-14` and `4.25e-15`.
- The original compact M2 fixed-Gauss-20/adaptive-depth-8 error reference is
  indeterminate for completed compact cases: it does not reach the frozen
  `1e-8` convergence gate. Compact r6/q8 was interrupted during factorization
  before its integral, and compact r6/q12 was not run. The failed and missing
  cases remain distinct.
- A separate Duffy quadrature protocol was committed before its measurements.
  For refinements 1 and 2, all 12 compact/regular × q5/q8/q12 cases pass q20
  versus q24 convergence (largest energy-integral relative difference about
  `3.0e-9`); energy-error norms decrease with refinement for both bodies.
  The completed r4/r6 matrix brings the total to 24/24 combinations, all
  passing q20/q24. The exact error norms, degrees of freedom, protocol and
  execution record are in the claim report. The r4/r6 command took 3710.47 s
  real; the result session disappeared before its process exit code could be
  recovered, so no successful exit code is claimed. A read-only review
  confirmed the integration method and corrected minor table rounding. The
  report distinguishes measurement code `c48d97d` from the later reporting
  correction `c6ab775`; unconverged q20 norms now serialize as `null`.
- The Rust-generated body files were not checked into the branch, but the
  report now gives the command to recreate them from the frozen source commit
  and verify their hashes. The claim remains limited to one frozen witness.

### Blind-pocket opening rim and operation history

- Branch [`codex/pocket-opening-rim`](https://github.com/jeffwitz/SolidCraftTrivariate/tree/codex/pocket-opening-rim)
  is at `fef41f75950822fb1a9a09ea2c0ca6c4b1ad642c`, based on connected-pocket
  code tree `f4a702bc9d52f8fe4ea618701665ef5708031fee`. Its public kernel
  adapter maps the body exactly into the pocket's right-handed frame, calls
  the existing native cap editor, and maps only changed parents back. The
  blind floor, connected neighbor and exact interface maps remain unchanged.
- The tested class is limited to circular blind-pocket openings on connected
  two-parent prism bodies. At `r/16`, a fixed-seed generator covers 50
  excentered/centered requests, dimensions, depths, entry caps, scales,
  translations and six signed right-handed axis frames. All 100
  fillet/chamfer edits passed; same-witness metamorphic checks confirmed exact
  normalized controls under translation, signed axis permutation and uniform
  scale `×2`.
- At the separately tested discrete ratios `r/12` and `r/8`, an ignored-by-
  default T3 test checks the same 50 seeds for fillet and symmetric chamfer
  (200 native certificates total). These points do not establish continuous
  size acceptance or monotonicity. The exact T3 command on `fef41f7` was:

  ```bash
  rtk cargo test --profile iter --locked --offline --test pocket_opening_rim opening_rim_accepts_r12_and_r8_on_fifty_seeded_connected_bodies -- --exact --ignored
  ```

  Result: 1 passed, 5 filtered out; 36.17 s.
- The latest combined connected-pocket/opening-rim target on `fef41f7` was:

  ```bash
  rtk cargo test --profile iter --locked --offline --test connected_blind_pocket --test pocket_opening_rim
  ```

  Result: 9 passed, 2 ignored; 22.00 s test time. Case index 7 (state seed
  `0xadcac756ddb7562b`) at `3r/16 = 0.5 mm` is atomically refused as
  `native_cap_cell_folds`; the exact Jacobian certificate returned `Negative`,
  so this is a certified fold, not a size-limit result. No continuous upper
  limit or monotone size range is claimed.
- The complete shared `tests/section_patches.rs` target was rerun on the final
  code/test branch tip `fef41f7`:

  ```bash
  rtk cargo test --profile iter --locked --offline --test section_patches
  ```

  Result: 41 passed, 29 diagnostics ignored, 0 failed; 83.73 s test time.
  Formatting and `git diff --check` had also passed on this branch.
- The production addition is kernel-only. It does not add a SolidCraft plugin
  route, NativeHistory variant, sidecar field or persistent schema change.
- A read-only review found no production defect; the generated tests were
  expanded afterward to include excentric centers and explicit same-witness
  invariance checks. A second read-only review of that test/docs-only follow-up
  confirmed the generator coverage and found no blocking issue; it ran no tests.
- The doc-only NativeHistory proposal is available on
  [`luna/propose-blind-pocket-native-history`](https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/propose-blind-pocket-native-history)
  at `f7ddfb791d45596dea67f811558fb364257a1c5c` (parent `b719aa2`). It records
  the read-only API audit, proposed additive request fields and older-reader
  behavior; it implements no sidecar/schema change. Owner review is required
  before any persistent or plugin route is added.
- A read-only audit at `b715e287f6cb72710be1fd6a94250eb523124bf0` confirms
  that existing `NativeOperation` variants cover only cap treatment and
  through-cut; the latter serializes `through_all` and has no depth field.
  The plugin likewise refuses a partial depth in its current through-cut
  route. A persistent pocket therefore needs an owner-approved additive
  operation, codec, replay, sidecar and plugin route. A transient export would
  lose the parametric definition and would not satisfy replacement/reopen
  semantics.

A read-only review of the NativeHistory proposal confirms it is documentation
only and explicitly unapproved. The owner decision is to approve or reject an
additive `blind_pocket` operation and its replay payload: stable profile and
entry-face identity, exact local circle, direction and depth, plus whether the
compact/regular construction choice is replay context or persisted metadata.
Until approval, do not add a persistent feature, sidecar codec or user-facing
plugin route. Safe preparatory work remains possible for selection lineage,
clear refusal messages and transient adapter/atomicity tests that do not alter
the persistence contract.

### Connected blind-pocket STEP export blocker

The ignored regression `connected_blind_pocket_and_opening_rim_export_split_step`
was run explicitly on `fef41f7`:

```bash
rtk cargo test --profile iter --locked --offline --test pocket_opening_rim connected_blind_pocket_and_opening_rim_export_split_step -- --exact --ignored --nocapture
```

It failed as expected (0 passed, 1 failed, 0.58 s). Split-edge export reports
`nonmanifold split boundary edge` for the source, pocket, fillet and chamfer
bodies, including before any pocket edit. The temporary legacy exporter emits
STEP for source, pocket and chamfer, but refuses the fillet with
`legacy view incidence: invalid block net`. The regression should remain
ignored until topology is fixed; this is not a qualified STEP path.

Temporary artifacts for generated case 0 at `r/16` were read by FreeCAD
26.3/OCCT: source, pocket and chamfer each imported as one valid closed solid
with one shell. Source volume was 28,512 mm³. OCCT measured the pocket at
25,616.70822986487 mm³ versus the Rust oracle 25,616.707640198714 mm³
(relative difference `2.3018811e-8`), and the chamfer at 25,610.294130586
mm³ versus 25,610.29355930238 mm³ (relative difference `2.2306797e-8`). No
fillet STEP artifact was available. These are one-witness checks only and do
not resolve the split-edge failure.

The error in `split_shell::sew` is specifically a boundary edge whose use
count differs from two. The separate `inconsistent split boundary winding`
error handles two uses with the same orientation and was not observed. Keep
the topology regression as a concrete blocker; do not suppress the check or
interpret a valid native body as proof that the STEP shell is closed.

A temporary detached-worktree instrument identified the first source-body
use-count failure: `edge 6` has vertices `[12, 5]`, homogeneous endpoints
`[[-30,-42,55,1],[-48,-42,55,1]]`, and one use: face 1, block `target#0`,
feature `target/face/1/false`, side `v0`, forward, loop side 1. Geometrically,
this straight edge lies at the intersection with the target's upper cap, but
the corresponding cap coedge is absent from the use list. The first failures
after the pocket edit are also one-use edges: edge 2 on pocket, fillet and
chamfer, with endpoints `[28,2]` (renumbered `[36,2]` on edited variants) and
homogeneous controls `[[-30,-42,55,1],[-168,-210,275,5]]`. These diagnostics
localize the failure to missing boundary incidence on the derived raw rings;
they do not yet distinguish an omitted cap coedge from an unsplit T-junction.
The temporary instrumentation and its detached worktree were removed. No
production correction has been implemented. A follow-up raw-ring enumeration
was stopped before the test ran when Cargo began rebuilding dependencies; it
produced no additional evidence, so whether the cap curve is absent or merely
subdivided differently remains unresolved.

## Not run or not claimed

- No candidate branch was merged into `main`; remote `main` remains at
  `4b18dac7d505254195e0f63120e79c419f67c7e6`.
- No full repository `make check`, `make check-published-geometry`,
  `make check-full`, SolidCraft GUI reception or end-to-end plugin pocket
  workflow was run.
- The generated geometry tests are not a mechanical qualification. M2 Duffy
  results are not generalized beyond the frozen body, field, material and
  analysis space.
- The STEP audit is one external witness, not a corpus-wide OCCT audit.

## Next actions

1. Review the candidate branches and decide the additive `BlindPocket`
   NativeHistory/sidecar contract before any persistent SolidCraft route is
   implemented.
2. Fix connected-body split-shell STEP incidence in its own capability branch,
   retaining the current failing regression until coedge topology is correct.
3. Keep the opening-rim size claim discrete at `r/16`, `r/12` and `r/8`; the
   strict fold at `3r/16` remains a negative certificate, not an estimated
   size threshold.
4. Present the candidate branches for owner review. Keep `main` unchanged until
   integration is explicitly approved.
