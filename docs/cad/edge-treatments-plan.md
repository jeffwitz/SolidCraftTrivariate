# Edge-treatment campaign plan

**Current construction priority (2026-12-01):** the owner-authorized
[embedded-edge capability](../capabilities/embedded-edge-treatments.md)
and D6 persistent parents govern new geometry work. The original ordering
below is retained for its host and regression gates; it does not authorize
extending persisted Bezier-chain construction. The parent-preserving straight
extrusion-edge implementation was integrated into `main` from
`codex/nurbs-curved-edge-treatments` at `5d088b4` on 2026-12-02. This plan is
historical wherever it conflicts with the persistent-parent decision; use the
capability and architecture documents for current admitted behavior.

**Integration target:** `main`
**Baseline:** `87ab5416aba3d353201a53cda9f9df59e1cf5c5a`
**Current normative contract:**
[embedded-edge-treatments.md](../capabilities/embedded-edge-treatments.md).
The original [edge-treatments.md](../capabilities/edge-treatments.md) remains
as a legacy contract and offset reference.
**Status:** [../STATUS.md](../STATUS.md)
**P1 design-export extension:** [design-B-rep capability](../capabilities/design-brep.md)
and [SolidCraft addendum](design-brep-solidcraft-addendum.md). Its A1-A3
gates precede P2 ribbon wiring.

This is the historical implementation plan for native chamfers and fillets
plus the SolidCraft adapter. It does not override the persistent-parent
decision or the current capability's admitted scope.

## 1. Baseline and prior work

The starting revision contains several fixture or family paths:

- bracket cap rails and inner return in `edge_treatment_complex.rs` and
  `edge_treatment_return.rs`;
- FieldCraft bore mouths in `bracket_edge_edit.rs`;
- annulus rims in `annular*.rs` and `rational_sector.rs`;
- S3 stock rims and lip rail in `s3_stock_rim.rs` and `s3_offset_rail.rs`;
- outside stock corners currently handled by the host.

Fixture-specific admissions to remove include the rail planes `x=0` and
`y=0` at `z=40`, the cap heights 40/0, return recognition by schema name,
center `(14,14)`, radius 6 and contact points `(8,14)` / `(14,8)`, the
bore-mouth rule `axial length / 32`, and an S3 offset rail with its source
curve embedded in production code.

A rigidly translated matched bracket (+5 mm in z) is refused by the family
audit before treatment. This campaign must operate on an audited native
complex independently of the recipe family.

The local NURBS constructor from `archive/parametric-nurbs-edge-treatment`
and commit `7b9e4f97736e3bd528c261a7dafb9d632a080cba` may be reused only after
review. It is not wired into whole-model selection. Known issues to close:
whole-chart indeterminate certificates were accepted, circular arcs were
admitted by floating-point fit, frames were checked at sampled stations, the
reported tolerance (0.001 mm) conflicts with a 5e-4 mm frame tolerance, and
arithmetic helpers are duplicated. Never merge its stale branch wholesale.

Keep and generalize axial knot insertion, chamfer/fillet profiles, exact arc
homothety, Hermite rails with interval Taylor bounds, atomic refusal,
operand history and undo, and independent STEP oracles.

## 2. Construction contract

### 2.0 Kernel design B-rep and hidden V-rep partition

The audited trivariate block complex is the kernel's internal V-rep. Its
blocks, spans and internal partition boundaries are not the host's design
faces or selectable edges. Keep the existing partition-shell `export_step`
behavior unchanged for diagnostics and regression compatibility; add a
separate design-B-rep export path for the host.

A design face is owned by explicit feature lineage:
`(operation_id, role, sketch_entity_id)`. Distinct sketch entities remain
distinct design faces even when their curves are tangent or their supporting
surfaces are coplanar. A design face may collect multiple V-rep boundary
patches only when the complete provenance key and exact supporting-surface
and parameter-map predicates agree. Every exported design face maps back to
its contributing V-rep patches, and every exported patch has exactly one
design-face owner. Preserve the source parameter interval and orientation. If
one audited patch spans more than one source entity, lineage must partition
its parameter domain into exact, non-overlapping subpatches whose union is the
whole patch; otherwise the design export is refused.

Design edges are formed from design-face coedges, not from internal block
seams. Chain consecutive boundary spans only when they have the same explicit
design-edge lineage and exact endpoint/parameter continuity. Export exact
trim loops, orientations and p-curves only when their surface parameter maps
are proven. Reuse an exact planar, cylindrical, ruled or assembled rational
B-spline support when available; otherwise return a typed design-export
refusal. Do not fit a carrier from samples.

Missing or ambiguous `(operation, role, sketch entity)` provenance is a typed
unavailable result. Never infer it from coplanarity, block IDs, coordinates,
coarse `feature` strings or a STEP face index. Builders must thread this
lineage into the audited model as they construct each boundary patch; legacy
models without it remain valid V-reps but are not eligible for a design-B-rep
export or host edge selection until explicit lineage is supplied.

The SolidCraft body displays the design B-rep by default. The V-rep partition
is available only in an opt-in diagnostic view and is not part of ordinary
face/edge selection. Face names derive from persistent operation and sketch
entity IDs, not from block numbering. Edge selection resolves through the
design-edge-to-V-rep map. The same design-face map can drive boundary
conditions on all contributing patches.

The plugin is not required to use STEP as its live geometry transport. A
STEP-free SolidCraft 0.51.2 probe has shown that `timeline.add` accepts inline
`ImportRecords`; its lifecycle and current limits are documented in
`solidcraft-direct-records-probe.md`. The production route must additionally
carry exact design surfaces, loops and a kernel-owned map between semantic
operation/entity identities and host record indices. STEP remains the portable
interchange/export path. SolidCraft drops semantic STEP face labels on import,
so STEP is blocked only for live identity transport. Do not substitute
generated host names, record indices without a hash-bound sidecar, or
geometry-only matching for semantic provenance.

### 2.1 Classification

Classify each crease from the audited geometry:

| Class | Predicate | Construction |
|---|---|---|
| T | Tensor boundary curve of incident blocks, frame defined by face tangents | Edge-span construction (§2.2) |
| V | Extrusion-parallel crease between two lateral sweeps of a 2.5D body | Section edit and re-plan (§2.3), or edge-span fallback if implemented |
| C/F | Cap or pocket-floor crease against a lateral face | Edge-span construction specialized to the treatment span |
| X | Interior crossing, non-manifold or unsupported partial-face topology | Typed refusal until a construction is qualified |

### 2.2 Edge-span construction

For each block incident to a crease chain:

1. Insert knots in both transverse directions at the setback parameters,
   exactly, without changing the untreated geometry.
2. Propagate each knot across conforming interfaces on the block-face
   incidence graph until every affected complete trace is subdivided
   identically. Refuse with `ClosureBudgetExceeded` above the declared budget.
3. Rebuild only edge-adjacent corner spans. Compose the treatment with the
   source edge and its frame. Construct each modified interface trace once
   and assign the same homogeneous coefficients to both incident sides.
4. Establish geometric validity under D4, audit the whole complex and preserve
   design-face provenance. A construction may declare collapsed rows, rails,
   edges, vertices or parameter faces. Do not require a strictly positive
   Jacobian over the entire closed span or restrict singularities to contact
   rails. Prove that the physical map does not fold, reverse, self-intersect
   or overlap; verify exact shared traces, shell closure, material coverage
   and the treatment error bound. Record the singular locus. The treatment
   face is new; unchanged adjacent design faces keep their identities.

Generalize the bracket cap sweep and the reviewed NURBS constructor into this
one path. Do not preserve them as separate special-case operators.

### 2.3 Section edit

For class V, edit the planar section corner, rebuild the section partition
with the existing planner and transfer design-face identities through the
extrusion. If the planner refuses, try §2.2 if available; otherwise return
`SectionPlannerRefused`.

### 2.4 Exactness

| Curve and frame | Requirement |
|---|---|
| Pythagorean line, planar faces | Exact construction |
| Other line | Quantize at the shared `QUANTUM`; record and certify tangency defect |
| Circular arc detected by an exact rational-control condition | Exact homothety or exact rotational frame; no floating-point fit admission |
| General rational curve or nonconstant frame | Certified rational approximation within `APPROX`, with method/domain/deviation bound recorded |

Sampling is diagnostic only. Admission requires an exact predicate or a
proven bound.

## 3. Junction and refusal policy

In order: tangent-chain continuation; a two-crease vertex miter with a third
edge untreated when exact or certifiable; three equal-radius creases at an
orthogonal convex corner when a spherical patch is certifiable. Other cases
return `JunctionUnsupported { kind }`.

Stable refusal codes are: `OperandNotNative`, `HostIdentificationFailed`,
`UnsupportedEdgeClass`, `OffsetNotCertifiable`, `SizeExceedsLocalLimit`,
`InteractionWithFeature`, `JunctionUnsupported`, `ClosureBudgetExceeded`,
`SectionPlannerRefused`, `CertificateNegative`,
`CertificateIndeterminate`, `ArithmeticOverflow` and
`AnalysisModeUnavailable`. A refusal records the chain, failed measurement,
and unchanged previous state. Extend this enum only through the coordinator.

## 4. Frozen public API

The coordinator owns and freezes the following types in `src/edge_ops/`:

- `EdgeTreatmentRequest`: audited operand, persistent selection (design-face
  pair plus piece index for an edge), operation, geometry-first CAD mode and
  optional explicit approximation override. Analysis qualification is
  deferred; it is not an alternate admission gate for a geometry edit.
- `EdgeTreatmentOutcome`: `Accepted { model, report }` or
  `Refused { code, details, previous_model }`.
- `ConstructionReport`: per-chain class and curve type; exactness or certified
  error; method and domain; regularity; singular sets; certificates; affected
  blocks; knot-closure size; and added/removed volume.
- `RefusalCode`: §3.

Lengths are exact rational millimeters. `APPROX` defaults to 1 µm; a value
above 10 µm requires an explicit request field. No agent changes these types
without the coordinator.

## 5. Team and ownership

The coordinator owns the frozen API, `lib.rs`, CLI dispatch, Makefile,
plugin manifest, status page, integration and merges. Initial branch names are
recorded in `docs/STATUS.md`.

| Role | Responsibility | Starts after |
|---|---|---|
| A — Foundations | Shared exact arithmetic; `src/tolerance.rs`; family-independent complex audit; invariance harness; bounded fast checks | Frozen API |
| G — Corpus/oracles | Frozen corpus, generators, independent oracles, runner and coverage report; use only the public API and frozen types | Day 0 API |
| B — Topology/identity | Crease detection, tangent chains, STEP persistent names, host-name resolution with geometric verification | A's exact module and audit |
| C — Curves/frames | Curve classification, exact/certified offsets, frames and junction primitives | A's shared module |
| D — Construction | Edge-span construction, closure, certification, ported bracket/NURBS path and removal of fixture paths | A and C contracts |
| E — Section path | Class V section edit and re-plan | A's audit |
| F — Plugin | SolidCraft adapter, sidecar, body status, undo/redo, errors and desktop tests | B identity API |

The coordinator reviews ancestry and the full diff before authorizing each
agent commit. Every work branch starts from the current `origin/main` and
must satisfy `git merge-base --is-ancestor origin/main HEAD` before a commit.
Integrate into `main` in dependency order. Keep production changes in each
review unit below about 800 net lines.

## 6. Phases and gates

### P0 — Foundations and frozen corpus

Freeze API types; shared exact module and tolerances; family-independent
complex audit; generator inputs and corpus manifest, committed before any
construction measurements. Audit translated, axis-permuted and scaled
brackets. Add CI generality gate. Exit: fast checks pass and all published
geometry is byte-identical to the baseline.

### P1 — Identification and curves

Thread operation, role, sketch-entity and design-edge lineage through
builders into the audited V-rep. Build the internal design-B-rep face/edge
maps and exact carrier/p-curve path without changing the diagnostic
partition-shell export. Qualify live transfer through SolidCraft's internal
geometry API first; use STEP labels for host selection only if the importer
preserves them. Exact line/arc classification and offset oracles pass. Exit:
no geometric-only host identification path remains, and unavailable
provenance is refused explicitly.

### P2 — Lines/arcs and 2.5D construction

Qualify T, V, C and F for convex and concave line/arc creases, both operations,
geometric mode and tangent chains. Route bracket, FieldCraft bore mouths,
annulus and S3 stock rims through the generic path. Exit: fixture-specific
paths are removed; their legacy regressions pass through the generic
operator.

### P3 — General curves and junctions

Use certified rational offsets (including an S3 lip instance), then qualify
miters and spherical corner junctions. Analysis qualification is deferred
and is not part of this CAD-construction campaign. Record each singular set;
do not make field spaces, singular quadrature or regular-map reconstruction a
construction gate.

### P4 — SolidCraft plugin

Ribbon Fillet/Chamfer issue the frozen kernel request for native bodies using
the design B-rep as the host-visible/selectable topology and the hidden V-rep
mapping as the kernel target. Prefer direct internal geometry transfer when
it preserves exact provenance; STEP remains the portable export. Apply
accepted results with one atomic timeline edit; undo/redo and sidecar
save/reopen restore exact states. Refusal shows code and failed measurement,
then offers a host operation only as an explicit choice that changes status
to `host only`.

### P5 — Full campaign and report

Run the full corpus and generated campaign, compute per-class coverage,
publish the report and update the capability/status pages. Do not claim
generic support for any class below threshold.

## 7. Corpus, requests and acceptance

### 7.1 Frozen corpus

Include every `tests/references/*.recipe.json` (26 at baseline) and
`filleted-bracket.model.json`; polygon corpora (45 historical, 12 additional,
11 held-out); face-profile extrusions; oblique pockets; crossed tools and
Steinmetz; NURBS cross/multiloop and G2 plates; primitive revolution;
FieldCraft stacks; S3 pockets; four-linear, four-quadratic, ten- and
twenty-sector annulus; every plugin body/selection fixture; and at least 200
seeded generated bodies (boxes with features, rounded rectangles, slots,
polygon and spline outlines, and two-depth blind pockets).

Generate for each body two translations, one axis permutation, one 90-degree
rotation and scale factors 2 and 1/2 where representable. Freeze seed, recipes
and hashes before measuring treatment performance.

### 7.2 Requests

For every crease of every body request both operations at small size (1% of
local feature size), medium (10%), limit size (95% of computed local
admissible size), and above-limit refusal. The active campaign qualifies CAD
geometry only: use the geometry-first D4 contract and record each singular
locus and proof. Do not run or require analysis-regularity modes as an
admission gate. Include face selections (all eligible creases) and tangent
chains, plus each supported junction available on the body.

### 7.3 Independent oracles

Recompute closed shell, exact traces and certificates independently. Compare
volume with analytic formulas for straight/circular cases, otherwise with
OCCT B-rep treatment of untreated STEP when available. Measure two-sided
Hausdorff distance against the independent oracle and require at most
`APPROX` plus oracle tolerance. Check design-face provenance, exactly one
new treatment face per chain, and byte-identical model/files after refusal.

### 7.4 Thresholds

| Criterion | Required result |
|---|---|
| Accepted output failing any oracle | 0 |
| Panics, untyped errors, partial writes | 0 |
| Invariance mismatches | 0 |
| Small/medium accepted requests on T, V, C/F line/arc creases without junction | At least 95% per class; every refusal explained |
| Limit-size requests on those classes | Report coverage; no minimum threshold |
| Legacy bracket, FieldCraft, annulus and S3 examples | Accepted through generic path; exact equality where both paths are exact, otherwise within `APPROX` |

Do not lower a threshold after a failed run. Write a blocker note and continue
other tasks.

## 8. SolidCraft identity, persistence and UX

1. The host imports and selects design-B-rep faces/edges. Qualify the direct
   internal geometry API for exact surfaces, loops and semantic identity. The
   current 0.51.2 STEP probe shows labels are dropped on import; this blocks
   only the STEP-selection route. Use that route only if labels become
   visible in `model.edges` and `model.faces`. Record the actual probe for
   whichever route is used.
2. Design face and edge names derive from operation/sketch provenance. The
   kernel resolves those names through its design-to-V-rep map. Geometry is
   only a verification predicate within `HOST_MATCH`, never the identity
   source.
3. Native bodies show status `native`, `native tool + host Boolean`, or
   `host only`. A host-only operation visibly changes status.
4. New native operands are in the document companion-directory sidecar keyed
   by host feature identity and content hash. STEP includes key and hash only.
   Existing STEP-comment operands remain readable.
5. GUI tests cover line/arc/spline, convex/concave, tangent chain, supported
   junction, visible host fallback, undo/redo, save/reopen and refusal.

## 9. CI and repository rules

- CI fails if production code under `src/` or `plugins/*/src/` contains
  fixture identifiers such as `filleted_bracket_v1`, `parameterized_bracket_v1`,
  `inside_fillet`, fixed-millimeter comparisons such as `== 40 *`, or local
  duplicate `gcd`, `lcm`, cross-product or Bernstein helpers.
- Invariance tests are the second half of the generality gate.
- Follow the four-tier cadence in [`docs/validation.md`](../validation.md).
  Run `make check-dev` and `make check-fast` during development, then targeted
  `make check-integration` for changed components. The exhaustive
  `make check-full`, published-geometry replays and desktop qualification are
  reserved for T3 milestones; `make check` is the T2 compatibility alias and
  CI remains manual.
- `upstream/` is read-only. Record origin, revision, license, required notices
  and numerical contract before porting code.
- Stop after two distinct failed general approaches, a required product or
  mathematical decision, or when only special-casing remains. Write
  `docs/blockers/<date>-<agent>-<topic>.md` with attempts, obstruction,
  options and next input needed.

## 10. Deliverables

- Native frozen API, plus CLI `classify-creases MODEL OUTPUT` and
  `treat-edges MODEL REQUEST OUTPUT`.
- SolidCraft integration under `plugins/solidcraft-trivariate/`.
- `tests/edge_campaign/`: manifest, generators, independent oracles and
  runner; `make check-edge-campaign` for bounded checks and an explicit full
  campaign target.
- `docs/capabilities/edge-treatments.md` and
  `docs/results/edge-campaign/README.md` with revision, environment, corpus,
  per-class/curve/junction/size coverage, refusal groups, oracle results,
  invariance, legacy parity and timings.
- Updated `docs/STATUS.md` with current capability matrix, removed code and
  open blockers.

The final report names supported and refused classes based on measured
coverage. Do not call the result fully generic if the campaign table shows
refusals or missing classes.
