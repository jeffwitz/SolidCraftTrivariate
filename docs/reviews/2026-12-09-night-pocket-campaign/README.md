# Night campaign checkpoint: compact native pockets

This report tracks independent review branches from the same published
baseline. It does not claim that any candidate is already integrated in
`main`, and it is not a general mechanical claim.

## Git state

- Published `main` stayed at `4b18dac7d505254195e0f63120e79c419f67c7e6`.
- No changes were made to the user's existing dirty worktree.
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
- This is a kernel API candidate, not a plugin or history capability.

### S4.3 compact cap-band selector

Branch [`luna/s43-band-selector`](https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/s43-band-selector) at `9df3ff46b61ff6f697f933e0d1a0e32d493fa8c8`.

- A finite opt-in selector tried four normalized candidate bands in ascending
  order; it selected the first certified result without a monotonicity
  assumption. It does not alter editor/plugin defaults or persistence.
- The focused test passed 1/1, 182.00 s cold wall including compilation and
  6.47 s warm. The seeded T3 test passed 50/50 poses in 166.09 s.
- `cargo fmt --all -- --check` and `git diff --check` passed. The full
  `s43_compact_field` target, `make check-integration`, and plugin/history
  integration were not run.

### IGA analysis of compact and regular fills

Branch [`luna/night-pocket-iga`](https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/night-pocket-iga), current measurement implementation tip at this checkpoint `c48d97d05662bfbdd0aa68bdd52416b6b3bdaed5`.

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
  indeterminate: it does not reach the frozen `1e-8` convergence gate. This
  failure is preserved and not reinterpreted.
- A separate Duffy quadrature protocol was committed before its measurements.
  For refinements 1 and 2, all 12 compact/regular × q5/q8/q12 cases pass q20
  versus q24 convergence (largest energy-integral relative difference about
  `3.0e-9`); energy-error norms decrease with refinement for both bodies.
  For the compact body, all six r4/r6 × q5/q8/q12 cases are now complete and
  pass q20/q24; the r4 q5 energy-error norm is `0.00448706`, and the r6 q5
  norm is `0.00173552`. The regular body has completed r4/q5; its q20/q24
  energy change is `9.55e-15`. Regular r4/q8 and the remaining regular r4/r6
  cases are still running. A separate read-only reviewer found no Duffy
  coverage/Jacobian-weight defect for these frozen bodies. Results remain
  limited to this one witness.
- A reporting defect was found: nonconverged error norms were still serialized
  as numbers. The adapter will be corrected after the current matrix finishes;
  the current converged Duffy r1/r2 values are unaffected. The final claim
  report must record exact adapter SHA, command, environment and logs.

### Blind-pocket opening rim and operation history

- The earlier rim probe failed in a request classifier before reaching a
  geometric constructor because the legacy edge-operation path does not accept
  this persistent-body representation. A fresh kernel-only investigation is
  underway from the public connected-pocket tree `f4a702b`. The focused test
  now reaches the public `edit_cap` route and reproduces a typed
  `native_cap_unknown_wall` refusal on `feature/pocket/wall`, upper rim,
  `Fillet(1/2 mm)`. The cause is the native cap role filter excluding
  `blind_wall`; no production change has been made, and geometric preservation
  obligations are still under investigation. No rim operation is currently
  qualified.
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

## Not run or not claimed

- No candidate branch was merged into `main`.
- No full repository `make check`, `make check-published-geometry`,
  `make check-full`, SolidCraft GUI reception or end-to-end plugin pocket
  workflow was run.
- The generated geometry tests are not a mechanical qualification. M2 Duffy
  results are not generalized beyond the frozen body, field, material and
  analysis space.
- The STEP audit is one external witness, not a corpus-wide OCCT audit.

## Next actions

1. Finish the frozen Duffy refinements 4/6 if resource use remains safe; then
   correct the nonconverged norm serialization and finalize the claim report.
2. Finish the native blind-pocket rim investigation on a generic geometric
   class; preserve a typed atomic refusal if the lineage boundary blocks it.
3. Review the NativeHistory proposal with the owner before changing any format.
4. Present the candidate branches for owner review. Keep `main` unchanged until
   integration is explicitly approved.
