# Agent instructions (v2)

Start every session by reading `docs/STATUS.md`. It states the current goal,
the capability matrix, owner decisions and open blockers. For CAD and IGA,
follow [the priority reading path](#first-reference-for-geometry-and-mechanics)
below before choosing an approach. Then read the active contract files
that STATUS names for the task. Documents under
`docs/archive/` and `docs/LUNA.md` are historical references, not active
instructions. The T-spline research draft is deferred and is not an active
contract.

End every session by updating `docs/STATUS.md` (what changed, what is open,
what you need from the owner). Do not end a session with an unrecorded
partial state on `main`.

**Active contract (2026-12-06):** embedded cap treatments, read
[`docs/plans/2026-12-06-embedded-cap-contract.md`](docs/plans/2026-12-06-embedded-cap-contract.md)
right after STATUS (worktree `SolidCraftTrivariate-claude-p3`, branch
`claude/few-patch-sections`).

**Edge-treatment work (fillets, chamfers, preparation, section planner):**
read `docs/plans/2026-12-04-hard-problems-handoff.md` right after STATUS. It
is the single resumption guide: state of each lot, pending owner decisions,
verified facts with their regressions, validation record per revision and
commands. Keep it current at the end of every session on that work.

Working rules added on 2026-12-05 (owner):

- No backward compatibility during development (STATUS D7): change formats
  and algorithms directly and regenerate fixtures.
- Treatment supports are planned before the partition (STATUS D8).
- Iterate with `cargo test --profile iter`; keep the release profile for
  the tiers. Use a Cargo target directory private to each worktree and do
  not edit sources while a test command of that worktree runs.
- Tie every reported test result to the revision it ran on.

## First reference for geometry and mechanics

After `docs/STATUS.md`, **start with `docs/rtd/reference/cad-to-iga.rst`**
for any work on volume construction, partitions, continuity, quadrature,
stress or automatic solver selection. Follow the relevant sections below
before proposing a new representation or inferring a rule from a test part.
The reference explains the reasoning. The active capability and decision
records set the admitted class. Desktop controls and old trials can change.

* **Material and provenance (sections 1–3).** Read `proof-contract.rst`,
  `exact-arithmetic.rst` and `exact-interfaces.rst` in the same directory.
  Trace a region to its parent, orientation and design identity. Inspect
  `src/nurbs_body/views.rs`. Keep temporary cuts out of the design history.
* **Regularity and fields (4–6).** Start with `shared-volume.rst` and
  `docs/rtd/explanation/regular-maps.rst`. For the compiled straight sweep
  and shared crossing check the closed-span proofs in `src/exact/sweep.rs`
  and `src/exact/box_bounds.py` against `docs/capabilities/canonical-sweeps.md`
  and `docs/capabilities/canonical-crossing.md`. Preserve the layout on the
  protected edit or refuse it (`docs/capabilities/protected-rim-layout.md`).
* **Fitted studies and verification (7–9).** Follow `shared-volume.rst`,
  `docs/rtd/explanation/fitted-thb.rst`, `docs/capabilities/canonical-crossing.md`
  and `docs/capabilities/linked-thb.md` for the shared crossing. Check the
  actual study revision, field, quadrature and one-sided stresses.
* **Polynomial Rust field only.** For declared boundary zeros consult
  `singular-maps.rst`, `edge-continuity.rst`,
  `docs/decisions/2026-11-30-cad-first-singular-geometry.md` and
  `docs/capabilities/automatic-q2-continuity.md`. Check `src/nurbs_body/map_class.rs`
  and `src/extracted_space/quadrature.rs`. These integration rules cannot
  rescue a refused shared span.
* **Physical grid (`docs/rtd/reference/physical-splines.rst`).** Consult
  `docs/capabilities/physical-grid.md` and `docs/reviews/physical-grid.md`
  before changing defaults or reviving a fitted stress correction. Check
  `scripts/solve_native.py`, `scripts/physical_desktop.py` and
  `scripts/experiments/physical_grid.py`. Run `tests/test_physical_grid.py`
  and `tests/test_physical_default.py` as specified in the capability.
  Retain failed controls. Compare direct tensor values, equilibrium,
  support selection and quadrature sensitivity separately from seam jumps.

Derive automatic choices from verified domains, correspondences, map
bounds and the requested physical problem. State which inputs are exact,
bounded or sampled. Keep the mathematical chapter independent of the UI.
Put commands, current controls and packaging in how-to and capability files.
Update the chapter and its diagrams when the underlying reasoning changes.

**Production language ([U0-R](docs/decisions/2026-12-21-rust-production.md)).**
Use Rust for the kernel, plugin and runtime path, including any required
companion and analysis worker. Python is for prototyping, tests, independent
oracles and offline tools. Do not count a validated Python prototype as
production or ship a Python fallback. Verify migrated paths without Python
and retain the U0 gates before removing an existing route.

## 1. Declare the kind of work

Every task is one of two kinds. Write the kind in the first line of the
branch description and in the commit messages.

- **Capability.** A reusable operator, adapter or refactor (for example a
  chamfer on planar cap rails, a curve offset, host edge identification).
  Required: a short spec in `docs/capabilities/<name>.md` (admitted class,
  inputs, refusals, tolerance, regularity mode), a seeded generator of
  admitted instances, near-miss refusals, integration tests, and an update of
  the capability matrix. No preregistration report.
- **Claim.** A quantitative scientific statement (convergence, comparison,
  coverage, cost). Keep the existing protocol: frozen protocol committed
  before the measurement, independent oracle, frozen corpus and held-out set,
  report under `docs/results/`, failed gates stay failed.

If unsure, the task is a capability. Do not apply the claim protocol to
engineering work, and do not publish a claim from capability tests.

## 2. Generality rules (non-negotiable)

1. Production code (`src/`, `plugins/*/src/`) contains no coordinate,
   dimension, count, entity identifier, feature name or schema name taken
   from a fixture. Allowed literals: mathematical constants, format/version
   strings in parsers, and named tolerances from `src/tolerance.rs`.
2. A capability admits a class described by geometric or topological
   predicates computed from the data (for example "the span is a circular
   arc", detected from its rational controls). It never admits an input
   because it recognizes a particular model, schema, center or radius.
3. Every capability is invariant under rigid motions and uniform rescaling
   within the input contract. Its test suite includes translated, rotated
   (by axis permutations at least) and rescaled copies of every fixture.
4. Full capability qualification (T3) requires the seeded generator to
   produce at least the number of admitted instances stated in the spec
   (default 50) that all pass, plus the named fixtures. A named fixture alone
   never qualifies a capability. Routine T0–T2 checks use a small,
   mathematically diverse deterministic subset and do not claim qualification.
5. Making a required case pass by special-casing it is a failure, not a pass.
   If the general construction is not available, apply the stop rule (§7).

## 3. Architecture rules

1. Operators act on an audited geometric representation. Legacy operators may
   consume the audited block complex (blocks, design faces, interfaces,
   boundary shell). New native NURBS operations consume the canonical
   `native_nurbs_body_v1` through the shared library API; recipe families are
   input builders only. Do not route a canonical NURBS edit through persistent
   Bezier-cell cut propagation.
2. Do not add a new versioned family, schema or job format without a
   decision record in `docs/decisions/` approved by the owner.
3. Exact arithmetic and polynomial utilities (gcd, normalization,
   determinants, Bernstein evaluation, degree elevation, subdivision, knot
   insertion, homogeneous comparison) live in one shared module. Do not add
   local copies. When you touch a module that has a local copy, replace it.
4. Split a capability by responsibility: detect/classify, construct, certify,
   serialize. Keep new modules under about 800 lines and functions under
   about 80 lines; split before exceeding them.
5. Host adapters (the SolidCraft plugin) translate selections, call the
   library and apply results. They contain no geometric construction and no
   geometric tolerance of their own.
6. Tolerances are defined once, in `src/tolerance.rs`:
   - `QUANTUM`: quantization of host input (currently 1 nm);
   - `APPROX`: maximum deviation of a certified approximation from the
     ideal geometry (owner decision, see STATUS);
   - `HOST_MATCH`: verification envelope for host entities, derived from the
     tessellation tolerance that the host reports.
   No other numeric tolerance appears in production code.

### Persistent NURBS body contract

- The editable geometry for the native NURBS route is the persistent parent
  volume together with its exact knot vectors, control lattice, interfaces and
  design-boundary lineage. The approved wire formats are documented in
  `docs/decisions/2026-12-01-native-nurbs-body-format.md`.
- Store embedded design-edge semantics explicitly with the native body and
  operation history: stable design-edge identity, its incident design faces
  and piece, the owning parent(s), crease parameter and fold segments. Keep
  that identity after the physical sharp line is replaced by a fillet or
  chamfer so edits, replacement and replay resolve the original embedded
  edge. Do not expect future code to reconstruct this meaning from extracted
  cells or geometric coincidence.
- Distinguish a logical parent volume, its nonzero knot spans, temporary
  extracted Bezier cells, and user-facing design faces and edges. Extraction
  is allowed for construction, certification, evaluation and interchange; it
  does not create persistent volume identities.
- Knot insertion, degree elevation and control edits update the parent. Do not
  extend global propagation of Bezier cuts as the implementation of new
  native NURBS capabilities. Add a persistent parent split only for an
  explicit geometric or topological necessity and record its lineage.
- For a dimensional edit, [deform before changing topology](docs/decisions/2026-12-21-deform-before-repartition.md)
  (owner decision U0-E). Adapt neighbouring cells on the audited complex
  first. Change connectivity only for a documented geometric or regularity
  necessity under the admitted construction. Recheck orientation, owners,
  coverage and map quality; an inconclusive proof alone is not permission
  to repartition. Otherwise refuse atomically. Check numerical reuse separately.
- Prefer preserving supports and minimizing logical volume count among
  geometrically valid constructions. Do not repartition to anticipate IGA or
  solver requirements; analysis qualification is deferred.
- The plugin must expose design topology, not the internal extraction
  partition. Plugin migration to canonical NURBS persistence and semantic
  selection remains a separate capability gate unless STATUS says it is
  complete.

## 4. Exactness and approximation

- Construct exactly when the result is rational over the admitted coefficient
  field: knot insertion, degree elevation, subdivision and rational
  restriction; line or conic offsets only when the required normal and offset
  data belong to that field. A rational curve does not automatically have a
  rational unit normal or exact rational offset.
- Otherwise construct a certified approximation: a rational spline plus a
  proven bound on its deviation from the ideal geometry, at most `APPROX`,
  with method and domain recorded. Offsets of general curves and
  rolling-ball blends belong here. Do not search for exact constructions that
  the repository has already proven impossible (see
  `docs/results/s3-native-edge-feasibility.md`).
- Host input is quantized. "Exact" means exact on the quantized input; state
  it that way.

## 5. Geometric validity and deferred analysis

Record three separate properties for every constructed body:

1. **Geometric validity:** orientation, injectivity, boundary closure and
   material coverage, exact shared traces and absence of folds, intersections
   or volumetric overlap for the admitted construction. A failed strict
   positive-Jacobian test is not by itself a geometric rejection; use a proof
   suited to the construction, such as an exact radial/injective map argument
   and a complete non-overlapping cell decomposition. If geometric validity
   itself remains unproved, refuse for that geometric reason.
2. **Map regularity:** CAD geometry may have declared parameter-boundary
   singularities, including collapsed control rows, rails, edges, vertices or
   complete parameter faces. They are not limited to contact rails, and the
   Jacobian need not be strictly positive on the closed parameter domain.
   Record the singular set and its construction-specific characterization.
   Do not admit an interior fold, reversed region or physical overlap.
3. **Analysis admissibility:** this is a separate, later qualification of the
   actual parameter map, field space, integrals and quadrature. It is not a
   gate on CAD construction or design export in the current geometry-first
   work. Record it as `deferred` or `unresolved`; do not add analysis-space,
   singular-integration or reconstruction work to a geometry task unless the
   owner explicitly requests it. A singular map is not thereby claimed to be
   suitable for IGA.

Keep these statuses visible in reports and the host. Never replace proof with
sampling. A zero Jacobian or an indeterminate strict-positive certificate
alone neither proves invalid geometry nor qualifies a singular map for
analysis.

For geometry selection, preserve existing supports where practical and prefer
fewer logical volumes among candidates with proved physical validity. Spans,
control counts and construction time may inform CAD representation choices;
analysis cost and future solver convenience are diagnostic only and must not
cause repartitioning in this geometry-first work.

## 6. CAD host contract

1. All plugin solid geometry must be constructed in the trivariate kernel.
   Publish only a boundary reproducible from the complete stored native volume.
   This also applies to demos, bug fixes, helper scripts, delivered models and
   qualification evidence. SolidCraft supplies selections, sketch input, display
   and history. A host Boolean, a B-rep cutter, a STEP alone, a plausible volume
   or a native status label cannot establish native construction. If an operation
   cannot produce the complete result, refuse before changing the document.
   Bodies with downstream host geometry require a native reconstruction.
   Never execute, save, launch or distribute a B-rep substitute for a native
   operation, including diagnostics, parallel examples, temporary files and
   out-of-tree helpers. Disclosure or an explicit host-only label grants no
   exception. Keep the requested dimensions on failure. Only the native
   operator may construct the material. Use exact partial interfaces to
   localize splits. Check each saved document before adding a launcher.
   Route all host commands through the guarded plugin adapter. Changes to its
   allowlist or to the package grants require explicit owner review. Before
   delivering any .sc file as native, verify the actual saved artifact with
   `python3 scripts/check_native_solidcraft_document.py PART.sc --kernel KERNEL_CLI`
   for embedded operands. For native_feature_ref_v1 use the sidecar check
   `python3 scripts/check_native_feature_document.py PART.sc --companion DIR --kernel KERNEL_CLI`
   to verify digest, native replay and exact displayed DATA. Record the
   document digest. A successful host operation, screenshot or
   measurement alone does not qualify as a native delivery. Run
   `make check-native-plugin-policy` and the plugin tests for adapter changes.
2. Identify host entities using persistent host identity or explicit
   topological lineage when the host provides it. Verify the resolved
   identity geometrically within `HOST_MATCH`; geometry alone must not invent
   an identity. Qualify names through recomputation, splitting and supported
   edits before relying on their persistence in STEP.
3. Before a mechanical solve, check that the native model and the host body
   agree (volume, bounding box, sampled boundary distance). Refuse on
   disagreement.
4. Native operand persistence follows the owner decision recorded in STATUS.

## 7. Workflow

- Keep worktrees, external source checkouts, reusable Cargo/CMake builds and qualification artifacts in persistent user-owned directories. Temporary storage is for disposable intermediates only. Save and push reviewed functional checkpoints before starting the next campaign.

- Each agent uses an isolated branch from the current `origin/main`. The
  coordinator reviews ancestry and the complete diff before authorizing every
  agent commit, then integrates the reviewed commit into `main`. The owner
  approves changes to architecture, tolerances, formats, `AGENTS.md` and
  `docs/STATUS.md` decisions.
- Keep a pull request under about 800 net lines of production code; tests
  and fixtures excluded.
- Use the four validation tiers in [the validation policy](docs/validation.md):
  - T0 `make check-dev`: formatting and the fast library/unit loop; target
    under 15 seconds with a warm worktree build cache.
  - T1 `make check-fast`: T0 plus representative native geometry, treatment
    and refusal cases; target under 60 seconds warm.
  - T2 `make check-integration`: tests selected for the changed components and
    a few complete workflows; target under three minutes warm. Add
    `CHECK_PLUGIN=1` when the SolidCraft adapter is changed.
  - T3 `make check-full`: explicit manual qualification of exhaustive
    generated corpora, long transaction sequences, STEP/replay audits and
    scientific campaigns. It has no routine time budget.
- `make check` is a compatibility alias for T2. Do not run T3 campaigns on
  every edit, commit or ordinary integration. Run them at a capability or
  scientific milestone, or when the owner asks. The manual edge-generality
  workflow requires a `base_ref` that is a strict ancestor of the selected
  commit. Use the revision preceding the changes under review.
- Use validation receipts to reuse a successful result only when the source
  tree, exact command, toolchain, dependency locks, Cargo/Python configuration
  and relevant environment match. Receipts retain command, duration and log;
  a failed result is never reused as a pass. Receipts do not replace the
  geometric certificates executed by each kernel operation or the required
  counterexample regressions.
- `make check-dev`, `make check-fast` and `make check-integration` use the
  first nonempty value of `CARGO_DEV_TARGET_DIR` or `CARGO_TARGET_DIR`.
  If both are empty, use the current worktree's `target/`. Keep the chosen
  directory private to the worktree.
  Validation receipts remain under the common Git directory and are reused
  only when their fingerprints match. Cold compilation time is reported
  separately from the warm execution budgets. Desktop and Xvfb tests run on
  request or as part of a named T3 gate, not automatically in CI.
- **Stop rule.** Stop a task and write `docs/blockers/<date>-<topic>.md`
  when two different general approaches have failed, when the general
  construction needs a mathematical or product decision, or when the only
  way forward is special-casing. The note states what was tried, the
  obstruction, the options and what you need from the owner. Then move to
  the next task in STATUS.
- Commit messages are in English and describe the capability, not the
  fixture.

## 8. Tests and oracles

- Oracles are independent of the production code under test.
- Keep analytical references in `tests/references`, invalid inputs in
  `tests/counterexamples`, reproduced defects in `tests/regressions` with the
  assertion that fails on the old revision.
- Every capability retains generated tests (§2.4), discriminating invariance
  tests (§2.3) and near-miss refusals. T0–T2 select a few representative
  cases; T3 runs the full seeded generator and corpus. A refusal leaves the
  previous state byte-identical. Keep bug-revealing counterexamples in all
  applicable routine tiers.
- Sampling is diagnostic. A certificate names its domain and method. An
  incomplete proof yields an indeterminate result, never a pass.
- If a construction conflicts with its oracle, keep the counterexample and
  identify the faulty assumption before changing thresholds or scope.

## 9. Documentation

- `docs/STATUS.md` is the single active entry point and capability matrix.
- One active specification per capability in `docs/capabilities/`, updated
  in place. Plans describe ordering and milestones; they do not override the
  capability specification or owner decisions.
- Reports under `docs/results/` are for claims only.
- Documentation, comments, identifiers and commit messages are in English.
- Rebuild tracked geometry from its source recipe whenever a partition
  changes. At publication, run the repository-supported audits for the
  affected assets and record the exact commands; do not cite an unavailable
  Make target.

## 10. Upstream code and licensing

`upstream/` contains read-only references. Before reusing code, record its
origin, revision, license, required notices and numerical contract. The
license choice before distribution belongs to the owner.
