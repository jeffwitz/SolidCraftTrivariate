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
| Geometry transfer | Native-parent XML, mapping/audit artifacts, axis order, explicit C0 interfaces and h0-h2 readback | Exporter agent | Passed on the x64_y64 h0-h2 manifest family; `conforming-analysis` remains a refusal |
| G+Smo runtime | Pin and build optional G+Smo plus gsElasticity; reader and independent solver driver; external license audit | G+Smo agent | h0-h2 q16 mechanics run; dependency remains external and optional |
| Quantitative protocol | Freeze comparison spaces, loads, constraints, quadrature, observables and thresholds before measurements | Claim agent | h0 q16/q32 and h1/h2 q16 comparisons passed; h3 q16 protocol, no-solve inputs, comparator and pre-run pins are committed; mechanics remain pending |
| Integration | Review contracts, resolve shared interfaces, test on one final tree, update capability status | Coordinator | h1-h2 results are on the candidate branch; not merged into `main` |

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
6. The frozen FieldCraft h0–h2 comparison passed. Any h3 extension requires
   its own frozen protocol, h3 manifest/mapper/boundary inputs and run pins
   before measuring; retain the same C0 Q2 geometry and do not claim q16
   convergence from h0 alone.
7. Test a recent native-history witness only after the FieldCraft route is
   understood. Singular compact pockets retain their separate analysis
   qualification and are not assumed admissible by this transfer task.

## Starting conditions

- Documentation PR #48 was merged into `main` as `8f9639ebc8ab888918dc3722b052476c25911287`.
- The feature branch `luna/gismo-elasticity-interoperability` starts at that
  SHA and records its initial specification and decision.
- The h0, h1 and h2 comparison protocols were committed before their
  respective solver invocations. The h1/h2 q16 protocol and run pins, including
  the h1/h2 results, are in
  [`rust-gismo-fieldcraft-h1-h2`](../results/rust-gismo-fieldcraft-h1-h2/README.md).
- Local environment audit found no preinstalled G+Smo/gsElasticity package.
  The pinned source build of target `gismo` with `gsElasticity` completed
  successfully in 526.34 s (CMake configure: 2 s; four build jobs; GCC 13.3,
  CMake 3.28.3; OpenMP/Pardiso off). This is an external `/tmp` build, not a
  system installation or a geometry/solver qualification. A compiled
  `gsFileData` reader smoke-test successfully loaded the upstream 3D rational
  `muscleBeam.xml` (one patch, degree (2,2,2), 3x3x3 controls, points and
  derivatives evaluated). This symmetric upstream sample does not qualify
  SolidCraft's axis/order convention; the asymmetric SolidCraft rational
  witness and q16 FieldCraft bundles are covered by the candidate geometry
  readbacks documented in the capability specification and h1/h2 report.
- G+Smo v26.09.0 at
  `0cf223f37f1ccb367dd7253937cee01c22ef881e` and gsElasticity at
  `48967e96d7c38ec84df62f6cedae275c11a75570` were used by the pinned build and
  comparison driver.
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

For the candidate h0-h2 FieldCraft family, those gates now pass: h0 has 104/104
comparison gates at q16/q32; h1 and h2 each have 20/20 q16 gates. The exact
numbers, output hashes, dependency pins and limitations are in the linked
result records. h3 remains a new, unstarted claim and is not included in this
qualification.

Report commands, dependency SHAs, compiler/build options, worktree revisions,
test results and measured durations. Keep failed or indeterminate gates
visible; do not relax thresholds after observing results.
