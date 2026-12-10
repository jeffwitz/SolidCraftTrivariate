# S5.1 — G+Smo interoperability

## Objective

Transfer the geometry produced by SolidCraft Trivariate directly to the
optional G+Smo/gsElasticity stack and independently solve the same linear
3D-elasticity problem with C0 interfaces. The first large witness is the
existing FieldCraft bracket. SolidCraft remains the geometry source; neither
engine may consume the other engine's stiffness matrix or reconstructed
geometry.

The active geometric and architecture contract is
[G+Smo interoperability](../capabilities/gismo-elasticity-interoperability.md).
The output boundary and optional-dependency policy are recorded in the
[decision record](../decisions/2026-12-09-gismo-interoperability.md).

## Workstreams

| Workstream | Scope | Owner | Current status |
|---|---|---|---|
| Geometry transfer | Native-parent and conforming-analysis XML, mapping/audit artifacts, axis order, interfaces and independent G+Smo readback | Exporter agent | In progress |
| G+Smo runtime | Pin and build optional G+Smo plus gsElasticity; reader and independent solver driver; external license audit | G+Smo agent | In progress |
| Quantitative protocol | Freeze corpus, exact comparison space, loads, constraints, quadrature, solver settings, observables and thresholds before measurements | Claim agent | Frozen at `17cb84e`; pre-run gates remain open; no measurements |
| Integration | Review contracts, resolve shared interfaces, test on one final tree, update capability status | Coordinator | In progress |

Each workstream uses a separate worktree. The exporter owns Rust export code;
the G+Smo agent owns C++/CMake files; the claim agent owns the frozen protocol
and independent comparison artifacts. No agent edits `docs/STATUS.md` or the
others' implementation files.

## Sequence and gates

1. Freeze the quantitative comparison protocol and corpus. Existing
   FieldCraft Rust tables are historical reference results, not fresh
   measurements for this claim.
2. Pin compatible G+Smo and gsElasticity revisions and record source notices.
   Build both as optional external components; do not vendor them or add a
   dependency to the kernel/WASM plugin.
3. Implement geometry export for asymmetric tensor-product parents. Validate
   degree, knots, rational weights, control-net ordering, domain maps,
   orientation and first derivatives using the actual pinned `gsFileData`
   reader and deterministic Rust/G+Smo evaluations.
4. Transfer exact C0 interface lineage. Refuse an unsupported partial
   interface or build a temporary exact conforming analysis view; never
   mutate persistent parents.
5. Run the cube affine patch check, then a conforming two-parent case and a
   rational geometry case. These validate the external driver and transfer;
   they are not substitutes for the FieldCraft comparison.
6. Run the frozen FieldCraft h0–h2 comparison first; h3 follows only after
   geometry, space, residual, force and energy comparisons pass.
7. Test a recent native-history witness only after the FieldCraft route is
   understood. Singular compact pockets retain their separate analysis
   qualification and are not assumed admissible by this transfer task.

## Starting conditions

- Documentation PR #48 was merged into `main` as `8f9639ebc8ab888918dc3722b052476c25911287`.
- The feature branch `luna/gismo-elasticity-interoperability` starts at that
  SHA and records its initial specification and decision.
- The comparison protocol was frozen and committed before any new solve at
  `17cb84e`; see
  [`rust-gismo-fieldcraft-elasticity-protocol.md`](../results/rust-gismo-fieldcraft-elasticity-protocol.md).
- Local environment audit found no preinstalled G+Smo/gsElasticity package.
  The pinned source build of target `gismo` with `gsElasticity` completed
  successfully in 526.34 s (CMake configure: 2 s; four build jobs; GCC 13.3,
  CMake 3.28.3; OpenMP/Pardiso off). This is an external `/tmp` build, not a
  system installation or a geometry/solver qualification. A compiled
  `gsFileData` reader smoke-test successfully loaded the upstream 3D rational
  `muscleBeam.xml` (one patch, degree (2,2,2), 3x3x3 controls, points and
  derivatives evaluated). This symmetric upstream sample does not qualify
  SolidCraft's axis/order convention; the asymmetric exported witness remains
  pending.
- Audit suggests G+Smo v26.09.0 at
  `0cf223f37f1ccb367dd7253937cee01c22ef881e` and gsElasticity at
  `48967e96d7c38ec84df62f6cedae275c11a75570`; these are candidates only until
  the pinned build is verified.
- G+Smo declares MPL-2.0. gsElasticity has no repository-wide license file;
  a source header carries an MPL-2.0 notice. Review all included notices
  before redistribution and do not vendor the module.
- The code graph indexer was unavailable in this run; code discovery used
  local source inspection after recording the failed index attempt.

## Acceptance evidence

The transfer is qualified only after the external reader successfully loads
the exported XML and independent evaluations match the Rust geometry and
derivatives within the frozen conversion envelope. The mechanical claim is
qualified only at the exact frozen protocol, with both engines independently
assembling the same rational Q2 spaces, loads and constraints. A successful
XML parse, a cube solve or agreement of degree labels alone is insufficient.

Report commands, dependency SHAs, compiler/build options, worktree revisions,
test results and measured durations. Keep failed or indeterminate gates
visible; do not relax thresholds after observing results.
