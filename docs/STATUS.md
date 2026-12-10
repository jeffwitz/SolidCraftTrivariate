# Project status

**Latest update (2026-12-10; candidate branch `luna/gismo-elasticity-interoperability`,
h0-h2 measurements pinned to `2d67a5b66689566046ed65ed9ec979146e9a4180`; based on
`main` at `8f9639ebc8ab888918dc3722b052476c25911287`): S5.1 FieldCraft h0-h3.**
Independent Rust and G+Smo/gsElasticity solves agree on the audited FieldCraft
geometry and rational C0 Q2 spaces through h2. h0 passed 104/104 frozen gates
at q16/q32; h1 and h2 each passed 20/20 q16 gates. At h1 (975 scalar DOFs),
the relative energy difference was `3.861e-13`; at h2 (6,399 scalar DOFs),
it was `2.872e-12`. Canonical displacement coefficient differences were
`8.112e-13` and `3.389e-12`, respectively. See the [h0 report](results/rust-gismo-fieldcraft-h0-r2-comparison-final.md)
and [h1/h2 report](results/rust-gismo-fieldcraft-h1-h2/README.md).

The separate h3 q16 claim is frozen in
[`rust-gismo-fieldcraft-h3-protocol.md`](results/rust-gismo-fieldcraft-h3-protocol.md).
Its no-solve preparation is complete: independent manifest, mapper and
boundary audits confirm 5,120 analysis patches, 14,144 C0 interfaces, 45,951
scalar / 137,853 vector DOFs, 320 mm² loaded area and +2,000 N resultant. The
Rust q16 job is generated and pinned. A fresh G+Smo bundle readback confirms
the corresponding mappings and traces without assembly or solve. The
level-3 result comparator and pre-run pins are now committed on the candidate;
the integrated input/comparator suite passed 32 tests. The h1/h2 records still
pass all 20/20 gates with the streaming reader. The pinned Rust h3 q16 solve
has now completed: 45,951 scalar DOFs, 1,256 iterations, residual `7.84e-11`,
strain energy `151.87884083322245 N·mm`, 176.77 s elapsed and 622,840 KB peak
RSS. Its result and log are recorded in
[`rust-checkpoint.md`](results/rust-gismo-fieldcraft-h3/rust-checkpoint.md).
The independent G+Smo h3 solve and cross-engine comparison are still pending;
do not describe the h3 claim as complete yet.
Partial-interface mechanics, general geometries and singular compact-pocket
analysis remain outside the qualified scope.

The candidate branch remains separate from `main`. An unrelated dirty
environment snapshot at
`tests/references/gismo_elasticity/campaign_environment.json` is preserved and
excluded from the measurements and commits.

The dated notes below preserve earlier checkpoints. Statements that say h0
or h1/h2 mechanics had not run describe those earlier checkpoints and are
superseded by this latest update.

**Active capability and claim (2026-12-09, candidate branch
`luna/gismo-elasticity-interoperability`, based on `main` at
`8f9639ebc8ab888918dc3722b052476c25911287`): G+Smo interoperability.** The
owner requested direct transfer of persistent SolidCraft NURBS volumes to
optional G+Smo/gsElasticity analysis, with C0 interfaces and a FieldCraft
bracket comparison. This remains candidate work; nothing from S5.1 is yet
integrated into `main`. The public documentation PR #48 is integrated in
`main` at `8f9639e`; its archive passed T1-T4 and CI, while graphical browser
reception T5 remains incomplete because the browser host was unavailable.
It has not been published to `gh-pages`.

**Frozen h0 pilot stopped (2026-12-10).** The authorized x64_y64/h0 sequence
completed SciPy q16 and q32, then stopped after Rust q16 K/F assembly was
followed by `solve-job` refusal `empty mechanical face selection`. Rust q32,
G+Smo q16/q32 mechanics, and the cross-solver comparator were not run. No
cross-solver result is claimed. The exact outputs and stop decision are
preserved in [the pilot record](results/rust-gismo-fieldcraft-h0-pilot/README.md).
The diagnosis is a stale `outer/outline` feature tag in the historical job:
the audited x64_y64 model exposes those same support/load faces as
`outer/profile`, and the frozen protocol already calls for that translation.
Candidate commit `4008dca4` applies the mapping only after reconciling the
hash-pinned audit, manifest, and source-face identities; its 24 focused runner
and comparator tests pass. This is job-preparation work only and has not been
used to rerun mechanics. The frozen sequence remains stopped; any new
measurement requires a newly frozen sequence and authorization. The last
full Python suite on this candidate (before the final audit-tamper test) ran
78 tests: 74 passed and four campaign-environment snapshot assertions failed.
The candidate worktree already contains an uncommitted environment snapshot
update whose report digest and readiness differ from the old frozen assertions;
its current readiness also says the production source/toolchain pins do not
match. I preserved that file and did not treat it as a valid run gate. A fresh
read-only capture after the selector-preparation commit was written outside
the repository to `/tmp/gismo-environment-after-selector-fix.json`
(SHA-256 `491c424d1c9f74c4dfb78428402e65f98bf24273728ba88f7e636a3673dad1bc`).
It also keeps `campaign_launch_allowed=false`; the exact blocker is that the
candidate's Rust production source/Cargo.lock does not match the frozen
production revision. The capture ran no assembly or mechanics.

The candidate exporter produces G+Smo XML plus geometry, boundary and audit
maps. Its five Rust tests pass on the combined branch, including 50 seeded
transformed parents, an asymmetric tensor witness, exact rational roundtrip,
and atomic refusal for partial interfaces. The native-parents mode currently
supports whole-side interfaces only; `conforming-analysis` remains a refusal.
The asymmetric witness has degrees `[1,2,3]`, shape `[3,4,5]`, nonunit
domains and nonuniform rational weights. Pinned G+Smo v26.09.0 read it from
XML. Four independent rational evaluations matched with maximum position
error `2.842e-14` and parameter-derivative error `7.105e-14`. Runtime
`geometry.id()` is not stable across imported objects; mappings therefore use
XML order and sidecar ordinals.

Pinned G+Smo and gsElasticity were built from explicit revisions in the
integration worktree. The integrated build took 27.25 s. The mapped-export
preflight explicitly applied one complete-side interface from
`boundary-map`, without `computeTopology`: two patches, one interface, 396
free vector DOFs versus 432 uncoupled, 90 shared trace pairs, q16 residual
`7.73962e-11`, and interface jump `2.22045e-16`. Four independent samples
matched positions and parameter derivatives within `2.842e-14` and
`7.105e-14`; the integrated checker rerun took 52.36 s. This is a geometry
transfer and synthetic affine preflight, not a cross-solver comparison.
The targeted exporter suite passes 5/5 (0.06 s), and the combined frozen
manifest/SciPy oracle suite passes 10/10 (18.975 s).

The separate claim branch froze the protocol before measurements and built
15 neutral h0-h2 manifests (index SHA-256
`79188b1c7c522b2d8aec5d92399a93868b52087f72db1f866a106421335fcbc7`). All
five recipe rebuilds on the frozen production revision were byte-identical.
The separately pinned geometry oracle matches the protocol SHA and reports
all five cases valid, each with a closed one-solid OCCT STEP readback and the
expected 10 blocks/11 interfaces. This closes the frozen geometric-input
gate; it is not a mechanics result. The actual pinned G+Smo `gsDofMapper`
permutation now passes all 15 manifests: 10/80/640 patches, 171/975/6,399
scalar DOFs, bijective per-component maps, and every oriented C0 pair equal
for x/y/z. The audit artifact SHA-256 is
`df3476d40cd831c0c5cce032db14d4cfeb20eeb966900e5f3e9b3118d890e59a`; its
deterministic rerun took 2.68 s, and the combined manifest/oracle/mapper suite
passes 13/13 in 18.554 s. The SciPy oracle passes its synthetic tests. The
pinned surface-integral audit now matches Rust and G+Smo support/load face
sets on all 15 manifests; q16 gives 320 mm², a +2000 N x-resultant, and the
expected moment within the frozen tolerance. Its artifact SHA-256 is
`de2d4f5c66bf734b061230188da6c065c852f7d96de790c6cfb0cecd9a0ff524`; the
rerun took 19.08 s; the combined Python suite now passes 22/22 in 32.09 s.
The frozen raw-NURBS gate passes: `cargo test --locked --offline --test
fieldcraft_nurbs_h1` passed 1/1 (8.48 s test time, 8.63 s wall on the candidate).
It exercises
the fixed Rust regression path only and is not a Rust-versus-G+Smo
observation. No FieldCraft cross-solver solve has completed. The stopped
pilot record above contains the SciPy observations and Rust selector refusal.
The frozen campaign
environment manifest now covers 44 input hashes and records the exact
compiler/runtime/build versions, binaries, CPU and kernel details, affinity,
governor, memory/process limits, and thread settings. Its file SHA-256 is
`d65aa713e74556258250a5ff954595596433cf1973b10d7bf75d9e06cefb7dcb`; the
embedded canonical SHA-256 is
`be7193a05ab006bf42b1dc76656c6eb1d1592c6aefe92e4f6fb7a7bebb0d6a82`. The
environment tests pass 6/6 in 1.311 s, and the manifest checker passes in
0.879 s. The recorded host is on `powersave` with the required thread
variables unset; a metadata-only child probe applies the protocol's four
thread variables and single highest-capacity CPU without changing the parent
or host. The existing G+Smo C++ preflight only solves a synthetic affine
case; there is not yet a FieldCraft x64-y64 h0/q16 comparative solve. The
existing Rust-only FieldCraft script is not a substitute because it also runs
q8/q24/q32 and does not compare the G+Smo solution. The h0 bundle converter
has been cherry-picked into the candidate at `d571a5f6` from
`claim/gismo-h0-bundle` (`4bce9117`), with the source-gauge weight-ratio
clarification at `91b45c1c`: its eight tests pass on the combined tree
(0.203 s). A new test verifies that q16/q32 exports share identical geometry,
source, boundary and geometry maps, differing only in quadrature metadata and
the dependent analysis-map hash. The converter performs no mechanics. q16/q32
bundles were regenerated with recorded file hashes. External G+Smo XML
readback of these refreshed bundles now passes for both q16 and q32 using the
pinned `fieldcraft_elasticity` driver's `--validate-only` path. Each output
reports 10 patches, 11 interfaces, 171 scalar DOFs and 513 vector DOFs, with
mechanics assembly and solve both false. The binary SHA-256 is
`7094ea6557fdbed6df61febd14c424bcb1aa1809f79bf12770ef8783e518b536`; the
q16 and q32 validation output hashes are `8095a02f987bd99b101aebabe9e53483032244245ceb2ff751e22e61614edf2d`
and `d89fc3d7dd0cb7b3c6783b6d3d465256f295cd9b0856e1d935fcb7a0b3b3a997`.
The commands and hashes are recorded in `fieldcraft_pre_run_gate_status.json`
and [the readback report](reviews/2026-12-10-gismo-h0-bundle-readback/README.md).
A Rust h0 Q2 matrix/load example is gated
by the pre-run record, pins the exact manifest bytes and sequence hash, and
compiles; it exposes canonical K/F only. Its attempted invocation was refused
by the disabled gate before assembly and created no output. The independent
raw-NURBS Rust test passed 1/1 on this candidate (8.48 s test time; 8.63 s
wall); this remains a Rust-only regression, not a paired observation. The h0 q16/q32
procedure is frozen in
`docs/results/rust-gismo-fieldcraft-h0-pilot-sequence.md` (SHA-256
`f9d89b14589b066e0f74d2142a870811ad8c8e068922859641d5078091023d3b`). A
separate C++ FieldCraft mechanics driver and fail-closed pilot gate are
integrated in this candidate. The refreshed environment manifest and final
executable/input pins remain pending, as does the result comparator. Do not
run the x64-y64 agreement pilot or start the corpus campaign until those
prerequisites are explicitly recorded and pass.
The campaign environment is an intentionally pre-authorization capture and
keeps `h0_pilot_authorized=false`; the separate pre-run gate and shared
authorization record control execution. The C++ gate also requires the Rust
h0 assembly-driver hash to be recorded alongside the G+Smo campaign binary.
The authorization command object has eight exact keys, including the Rust
h0 K/F assembly commands for q16 and q32; the C++ driver compares its actual
argv only against its matching `gismo_q16` or `gismo_q32` entry.
The isolated claim branch `claim/gismo-h0-pilot-comparator` adds a strict
post-run comparison CLI for SciPy, Rust K/F, Rust `solve-job`, and G+Smo q16/q32
outputs. Ten synthetic tests pass, including authorization, runner receipts,
cross-energy, matrix, equilibrium, and boundary-audit gates. No FieldCraft
assembly or solve was run. The comparator fails closed unless SciPy and G+Smo
outputs carry the frozen authorization/argv attestations and Rust provides its
hash-bound solve/K/F receipt; its digest is an authorization input.
The pinned research build uses external source checkouts and does not
redistribute gsElasticity. The audit supports local optional development use,
but no gsElasticity source or linked binary may be redistributed until the
coverage of files lacking notices is clarified; see the [upstream/build
audit](reviews/2026-12-09-gismo-s51-upstream-audit/README.md).
`NurbsBody::conforming_view()` is an exact temporary geometry view. On the
two-parent partial-interface witness, the pinned G+Smo reader imports its
three cells and the explicit C0 preflight reports zero jump for the identity
orientation. A second witness now verifies one swap-plus-reversal case
(`swap=true`, `flip_first=false`, `flip_second=true`), with exact sample
position/parameter matches, `dX` error `1.11e-16`, 54 paired trace entries,
and a `4.34e-19` interface jump. The targeted Rust tests pass 3/3 (0.05 s
test time). A clean-source pinned build passed in 590.80 s and the identity
witness rerun passed in 118.04 s; the non-identity checker passed in 3.50 s.
Other orientation combinations, general multi-neighbor T-junctions, and
analysis-basis/mechanical qualification remain open. The mapped preflight
also runs a synthetic affine smoke solve; no FieldCraft solve has run.
G+Smo remains optional and must not become a Rust-kernel or WASM dependency.
See the [FieldCraft comparison protocol](results/rust-gismo-fieldcraft-elasticity-protocol.md),
[preflight report](reviews/2026-12-09-gismo-s51-preflight/README.md),
[capability spec](capabilities/gismo-elasticity-interoperability.md), and
[S5.1 plan](plans/2026-12-09-s5-1-gismo-interoperability.md).

**Public documentation integration (2026-12-09, merged PR #48 at
`8f9639ebc8ab888918dc3722b052476c25911287`).** Maintained sources now build
the overview, Sphinx/Rustdoc manual, local MathJax, capability registry,
launcher and single-root archive. Archive checks T1–T4 and CI passed before
merge. T5 graphical browser reception remains incomplete because the browser
access host was unavailable; no visual acceptance is claimed. The change is
not published to `gh-pages`. See the
[documentation review](reviews/2026-12-09-public-documentation/README.md).

**S4.4 integrated in `main` (2026-12-09, `6b31b00`; qualified production
tree `c90090f`):** circular blind pockets use the certified five-parent
`CompactCoons` construction by default, with the regular nine-parent
construction as an explicit automatic fallback. Typed `NativeHistory`
persistence supports pocket creation, depth/radius replacement and replay of
later opening-rim treatments. The SolidCraft route is qualified for an
isolated uniform rectangular extrusion; a planner-built connected L-profile
witness is qualified for a single-span side parent beside a partial lateral
interface, preserving the other parent byte-identically. Multi-span targets,
general connected-body selection and connected-body GUI selection remain
outside the qualified class. Isolated GUI creation, replacement, in-session
Undo/Redo, save/reopen and audit passed; persistence of the host Undo stack
across application restart is not qualified. STEP export of partial
design-boundary regions was fixed by restricting a temporary parent copy;
persistent NURBS parents remain unchanged. See the [S4.4 closeout
report](reviews/2026-12-09-s4-4-pocket-closeout/README.md), [connected host
report](reviews/2026-12-09-connected-pocket-host/README.md), and [depth
replacement report](reviews/2026-12-09-blind-pocket-depth-replacement/README.md).

The capability matrix below describes the state already integrated in
`main`; candidate-only behavior is identified separately until reviewed and
merged.

**Active contract (2026-12-06): embedded cap treatments.** Read
[plans/2026-12-06-embedded-cap-contract.md](plans/2026-12-06-embedded-cap-contract.md)
first: problems found in SolidCraft on the owner's spline part (P1-P6),
the agreed strategy (S1 host faces by design region, S2 localized height
per contour, S3 plugin routed to the native operator `edit_cap`), state,
pitfalls and pending owner decisions.

**S3 integrated in `main` (2026-12-07, fast forward to `9ce6c21`, the
qualified revision; code `54ad9b0`).** Owner authorization with an explicit
exception to the 800-line PR guideline (one qualified revision, not split).
Reception report, logs and digests:
[reviews/2026-12-07-s3-integration](reviews/2026-12-07-s3-integration/README.md).
Storage decisions validated: [D-S3.1 to D-S3.3 and their
implementation](decisions/2026-12-07-native-history-storage.md).

- **In the kernel (library and CLI):** `section_patches::edit_cap` (native
  cap contour fillet/chamfer on a loaded `NurbsBody`: lines, exact circular
  arcs, certified polynomial splines, several contours of one cap, any
  order), `NativeHistory` (native replay for replacement/removal, atomic
  refusal), `NativeFeature` with sidecar revisions `native_feature_v1`,
  exact three-fillet vertex (library and tests only), the 3D certificate
  separating a proven fold from an inconclusive proof, and the CLI audit
  `audit-native-feature`.
- **Reachable from SolidCraft (plugin, shipped limits, headless and desktop
  GUI):** native sketch extrusion (ring planner), fillet/chamfer of a whole
  cap contour as `native_parent_edit`, replacement of an earlier edit,
  undo/redo, save/reopen without the planner, a new edit after reopen,
  the reported `section_rebuild` fallback after a proven fold (D-S3.2),
  atomic refusals shown as notifications, document audit by
  `scripts/check_native_feature_document.py`. Not reachable: the
  three-fillet vertex, partial contours, rational non-circular curves.
- **Spline corpus (generated, `native_cap_edits_of_generated_spline_holes`):
  61 edits pass, 11 refused:** 3 proven folds (`native_cap_cell_folds`,
  exact negative Jacobian point: chamfers of cases 5, 17, 23), 6
  inconclusive certificates (`native_cap_cell_inconclusive`, fillets of the
  same cases, not a proof of fold), 2 `native_cap_exceeds_native_integers`
  (case 10). Correction: the overnight handoff reported 63 / 9; that count
  was stale (`fef4957` gives the same 61 / 11), no outcome changed.
- **Open, not blocking S3:** P5, rational non-circular curves, partial
  contours, parent interfaces shown as host edges on planar caps (not
  reproduced with the current host; the split-edge export now writes one
  face per cap feature; existing documents need a refreshed import for byte-for-byte export audits), engine
  not shown by the desktop window after a success, the 6 inconclusive
  certificates, UUID uniqueness limited to one companion folder, orphan
  cleanup tool (deferred).
- `bench_poly_seeded_convex_20` (2026-12-08, owner option 3): kept as a historical publication of `172a6d7`, verified against its digests and frozen study instead of current-kernel parity (`tests/references/gallery_historical_references.json`); `make check-published-geometry` passes ([note](reviews/2026-12-07-published-geometry-bench/README.md)).

**S4.1 integrated in `main` (2026-12-07, library only; report [reviews/2026-12-07-s4-1-integration](reviews/2026-12-07-s4-1-integration/README.md)).** S4.2 (typed history, persistence, plugin route; below) integrated in `main` 2026-12-08; D10 and the opt-in S4.3 field are integrated below.
Corrected plan [plans/2026-12-07-s4-features-after-treatments.md](plans/2026-12-07-s4-features-after-treatments.md).
Isolation witness (`tests/s4_isolation_witness.rs`): after a native cap
fillet, every Bézier cell of the treatment span of every edited parent is
moved (exact evaluation), so knot insertion cannot isolate an undeformed
extrusion inside an edited parent; the earlier draft's isolation step is
withdrawn. First operator `section_patches::through_cut`
([capability](capabilities/through-cut-untreated-parent.md)): circular
through hole inside one untreated parent, containment proven exactly, the
parent replaced by four exact ruled patches (own sides unchanged, exact
circle), every other parent byte-identical, new wall treatable by
`edit_cap`; 72 generated cuts after a fillet or chamfer pass (T3), chamfer
of the new hole native (71/72, one explicit integer-capacity refusal),
replay with a replaced fillet keeps the cut and its chamfer
byte-identical. Not yet in `NativeHistory`, the sidecar or the plugin.
Needed from the owner: a decision record for the typed history request
(`native_feature_v1` gains a `through_cut` kind), and the choice to pursue
option A (compact parametric support of cap edits) for cuts inside treated
parents.

**S4.2 typed history, persistence and SolidCraft route (2026-12-07,
branch `claude/s42-typed-history`, integrated in `main` 2026-12-08).** Scope: the S4.1 class
only (circular through hole in a parent no treatment moved). Typed
operations in `NativeHistory` and the sidecar (decision
[typed native operations](decisions/2026-12-07-typed-native-operations.md):
`native_topology_edit`, partition change and provenance recorded; additive
`kind` in `native_feature_v1`, S3 revisions readable). In SolidCraft
(headless and desktop GUI, shipped limits): plate extrusion, spline fillet,
circle sketched on the top face and cut natively (no host Boolean), undo
and redo, chamfer of the new hole, save and reopen, replacement of the
first fillet with the cut and chamfer replayed, atomic refusals; volume
oracles exact; saved documents audited. Report
[reviews/2026-12-07-s4-2](reviews/2026-12-07-s4-2/README.md). General blind
holes remain open.

**Circular blind pocket (integrated in `main`, 2026-12-09).** The standalone
exact constructor, typed `NativeHistory` persistence, immutable sidecar
revisions, connected-body adapter, and SolidCraft route are integrated. The
five-parent `CompactCoons` construction is nominal; the regular nine-parent
construction is the explicit certified fallback. A 50-case generated family
of skewed quadrilateral prisms requires compact construction, exact interface
audits and atomic near-miss refusals. The fallback identity regression also
checks that the default fallback body exactly matches the forced regular
construction. The complete `blind_pocket` integration test passed on source
`c90090f`: 6 passed, 0 failed, 3 ignored (3.51 s test time; 3 min 29 s build).

The SolidCraft isolated-stock route covers pocket creation, opening fillet,
depth replacement with replay, Undo/Redo, save/reopen, sidecar audit and
native STEP readback by FreeCAD/Open CASCADE. A separate planner-built
connected L-profile host witness pockets its single-span side parent beside a
partial lateral interface, preserves the other parent byte-identically, and
exports one closed OCCT solid. The connected multi-span core target refuses
atomically as `connected_blind_pocket_target_not_single_span_prism`. The
connected plugin evidence has uniform global alignment; arbitrary local
frames, general connected-body selection and connected-body GUI selection
remain unqualified. The host Undo stack across an application restart is also
not qualified. Analysis admissibility of the singular compact map remains
unqualified; no mechanical qualification is inferred from geometric
certificates. Full scope and limits are in the [closeout
report](reviews/2026-12-09-s4-4-pocket-closeout/README.md), [pocket
capability](capabilities/circular-blind-pocket.md), and [connected pocket
capability](capabilities/connected-blind-pocket.md).

**D10 cut fallback (2026-12-08, library and headless plugin).** A through cut that cannot be built
locally (circle in a parent moved by a treatment, crossing its parent's
boundary) is rebuilt by the section path with the cut as a recipe hole,
reported `section_rebuild` / `repartitioned` with its reason, only after
the exact proof that the cut disk is at positive distance from every
earlier treatment band (setback, plus `APPROX` for approximated surfaces)
and from every contour; otherwise `through_cut_meets_treatment` or
`through_cut_meets_contour`, atomic. The hole keeps its design feature
(later chamfer, persistence, replacement of the fillet replay it). Not a
local cut in a treated parent (that remains S4.3). Section-path capacity
limits were counted before the nonstar extension: 83 classified
attempts (the first report's "60" excluded the planner refusals), 65
independent (29 local, 13 rebuilt, 23 rebuilds refused by the planner: 16
`section_patches_no_ring_plan`, 5 `cap_treatment_cell_folds`, 2
`cap_treatment_weights_changed`), 18 justified interaction refusals.
Headless SolidCraft (shipped limits): reported rebuild of a cut in a
fillet-moved parent (18.7 s), near miss refused with the document
unchanged, fillet replacement replaying the rebuilt cut, audits pass; some
section rebuilds exceed the shipped runtime limit. Report
[reviews/2026-12-08-s4-d10](reviews/2026-12-08-s4-d10/README.md).
The D10 chamfer STEP-export defect is fixed and integrated in `main`: exact
monotone rational straight edges are canonicalized only in the derived
boundary shell and split at exact foreign
vertices. Persistent parents and face maps remain unchanged. The D10
regression is active, rational T-junction tests cover two and three foreign
vertices and reordered faces, and the 66-cut T3 nonstar corpus now checks
STEP export after every accepted cut and follow-on chamfer (66 cut exports,
53 chamfer exports passed). Headless SolidCraft completed the D10 cut,
chamfer, replacement, undo/redo, save/reopen, native audits, STEP export and
readback. FreeCAD/OCCT imported one valid closed solid with relative volume
difference `2.58e-9`, inside the existing `1e-6` envelope. A dedicated GUI
instance opened the saved model with the trivariate plugin loaded; its
original visible import warning reported 22 repaired face orientations. The
integrated face-orientation correction imports that direct STEP and a simple
rectangle without repair warnings. The prior SolidCraft re-export also
imports without warnings, but has a distinct STEP representation. The GUI
pass was inspection only; edits and transaction checks ran headlessly. Full
results, commands and artifact hashes:
[S4 STEP sewing review](reviews/2026-12-08-s4-step-sewing/README.md); [STEP orientation diagnosis](reviews/2026-12-08-step-face-orientations/README.md).
Spec: [D10 through-cut capability](capabilities/through-cut-untreated-parent.md).

STEP face orientation correction integrated in `main` (2026-12-08; code commit `2a646de`, fast-forward from `6946719`). The owner explicitly waived graphical reception for this serializer-only change; no GUI result is claimed, and reception is deferred to the next functional milestone. The closed-cavity oracle passes (one solid, two closed nested shells, 28/28 topological normals point out of material). The 67 active gallery STEP assets and current STEP references were regenerated without changing any native model or recipe; the frozen `bench_poly_seeded_convex_20` publication and independent SolidCore STEP remain unchanged. `make check-published-geometry` passes, and FreeCAD/OCCT reread all 68 gallery solids as valid and closed. A freshly built plugin package passes the headless D10 cut/chamfer/replacement/undo-redo/export path and independent STEP readback. Its through-cut host command took 1408.3 s in this run. The separate generic `solidcraft-cli plugin test` has default-entry failures due missing sketch/body context; see [the qualification report](reviews/2026-12-08-step-face-orientations/README.md). The STEP serialization work is closed unless a new exporter defect is demonstrated.

**S4.3 compact-support cap field integrated in `main` (2026-12-09; opt-in
library API).**
`section_patches::edit_cap_compact` (the qualified `edit_cap` is unchanged):
band knots and hat blending make the cap edit's fields vanish exactly
outside a parametric band; the treated surfaces are the qualified ones
(exact map identity of every design face), and outside the band the map is
proven to be the original extrusion. Straight sides, exact arcs and
certified splines all certify for a band of about twice the setback (narrower
bands: proven folds, or inconclusive for splines). `through_cut` then
isolates a proven-plain slab of a treated parent (persistent split,
recorded) and cuts there: all four moved parents of a filleted square hole
take a local cut, refused on the globally filleted body. The band is
an explicit input to `edit_cap_compact`. The new opt-in library wrapper
`edit_cap_compact_auto` tries normalized bands `1/16`, `1/8`, `1/4`, then
`3/8`, returning the first certified result. It tries each candidate without
assuming monotone acceptance, stops immediately on non-band input refusals,
and reports every attempted band and its refusal code. The integrated
selector remains opt-in: it does not change the qualified `edit_cap`, plugin
or history defaults, and it does not persist the selected band. Its 50-pose
seeded invariance test passed on the candidate later integrated in `main`
(50/50; `1/16` produced an exact fold witness and `1/8` was selected). The
selector may exhaust its four candidates; there is no automatic fallback to
the global editor. Bodies stored with the global field need a replay or the
D10 fallback. Plan:
[plans/2026-12-07-s43-compact-cap-field.md](plans/2026-12-07-s43-compact-cap-field.md).

**Through cuts in nonstar ring sections (2026-12-08).** When the whole
parent cannot carry the ring, the kernel can restrict it to an exact
sub-box around the disk and preserve the surrounding material with exact
restrictions. The seeded campaign accepted 66 of 72 cuts (53 used a
sub-box); six exceeded coefficient storage. Of the 66 subsequent chamfers,
53 succeeded. On the D10 seed, the combined operators built 30 cuts
locally and rebuilt 12; 23 planner and 18 interaction refusals remain.
The combined changes were tested in the library. Desktop replay of this
extension is still open.

## Local cap review, 2026-12-06

Local review branch `review/embedded-cap-solution`, based on `bb52166`;
this note does not claim integration into main or a rebuilt SolidCraft
package. Correction `07e062c` restores disjoint upper/lower cap treatments
within the same parent and fixes the lower fillet's change to the untouched
height map. Independent validation: `section_patches` 24 passed (12
diagnostics ignored), two local-map proof tests passed, and the two-hole
locality diagnostic passed. Four new regressions failed on the base as
expected. Full scope and commands: [cap review and implementation
handoff](reviews/2026-12-06-embedded-cap-strategy.md).

The recipe constructor still changes the height representation throughout
the treated layer. The accompanying exact local-height witness proves an
interface with an unchanged neighbour, but is not the general native editor.
Next: introduce the existing-native-body cap operator, construct compatible
localization fields, certify its actual 3D maps, then persist/reopen that
native state in the plugin. Do not equate preserved IDs or recipe replay
with this completed embedded contract.

## Current state

The kernel edits persistent trivariate NURBS volumes directly. The public
edge operator is `edge_ops::treat_edges`. SolidCraft supplies a semantic
selection and commits the resulting native operand as one reversible edit.
The development priority is generated coverage and transaction latency for
the three recently added classes below. General side pockets after edge
treatments remain suspended. Circular blind pockets are integrated, with
their narrower admitted classes and qualification limits recorded above.

| Geometry or adapter | Evidence and limits | Active contract |
|---|---|---|
| Prepared extrusion-parallel edges | Generated convex and reentrant prism workflows cover fillets, equal and unequal chamfers, replacement and replay. Parent identities and protected traces persist. Knots may adapt on replacement. | [Embedded edges](capabilities/embedded-edge-treatments.md) |
| Vertical edge ending on a pocket floor | A straight orthogonal reentrant edge can reach the planar floor of a rectangular blind pocket. Coupled support edits must preserve the material below the floor. Results on other pockets are exploratory. | [Floor termination](cad/embedded-edge-operations/termination-l6a.md) |
| Upper and lower rims of a spline through-opening | Public transactions cover both rims, opposite-rim history and exact replay. A scalloped eight-span opening exercises internal contact knots at 0.25 and 0.5 mm. Admission requires a closed rim and a certified, separated offset strip in its collar. | [Opening treatments](capabilities/embedded-edge-treatments.md) |
| Straight exterior cap edge | The upper bound on setback comes from the editable layer and material clearance. Three generated stocks accept a first exterior treatment on the sharp aperture stock and preserve the opening, including exact replay. | [Perimeter construction](capabilities/embedded-edge-treatments.md) |
| Adjacent exterior chamfers | Two equal-setback bevel operations may have different sizes. The witness checks exact overlap volume and replacement of the earlier operation. Mixed fillet junctions remain open. | [Perimeter construction](capabilities/embedded-edge-treatments.md) |
| SolidCraft ribbon | Native edit, replacement, selection, Undo/Redo and save/reopen have desktop evidence on SolidCraft 0.52. An independent generated stock retained 16 parents through a 0.5 mm fillet and chamfer in the ribbon, with Undo/Redo and save/reopen verified. The delivered package at kernel revision `9a6099d` completed these desktop edits in 12.59 s and 5.81 s. | [Adapter contract](capabilities/solidcraft-embedded-vertical-edges.md) |
| Side spline pocket after edge edits | At 1 mm the spline makes a closed pocket on rectangular comparison stock. The twelve-parent edited stock requires a conforming backing transition. At 12 mm the tool also intersects the original opening. The ribbon refuses the edited-stock cut. | [Reproduction and geometric obstruction](blockers/2026-12-03-spline-pocket-on-treated-side.md) |
| Generality of the general edge path (in progress) | A seeded corpus of 24 planner bodies of different topologies is swept through preparation and the native transaction only. Integrated in `main`. All 24 bodies prepare (15 before). Vertical edges are admitted; the full sweep (about 20 min) has no certificate refusal and no arithmetic overflow; with planner corner supports (in `main` since `0a3f30c`, P3 note section 7) the acute gen20 vertices accept the four operations at 1/2, 1 and 2 mm through the public entry. The full sweep of `0a3f30c` (24 bodies) has no violation. Cap edges are refused (`LineageUnavailable`); they need a vertex structure and owner decisions O2-O6. | [Resumption guide](plans/2026-12-04-hard-problems-handoff.md) |
| Cap through-cut on a treated native body (branch `claude/plugin-p3-acceptance`) | A closed profile on the top or bottom cap of a prepared sketch-layer operand is cut through the whole height: the section is rebuilt with the new removal and the recorded edge treatments are replayed; a treatment that no longer fits refuses the cut and is named. Host joints tangent within one quantum are made exactly tangent (deviation below `APPROX`). Accepted in SolidCraft on an L profile with a 0.5 mm reentrant fillet and a fit spline. Open: reentrant fold capacity after re-planning, host edits of imports carrying an attached sketch, generator and invariance tests. | [Capability](capabilities/cap-through-cut.md) |
| Few-patch sections without triangulation (branch `claude/few-patch-sections`, phase 1 of 4) | Owner rule: no triangulation; few B-spline patches per contour with knot insertion. `section_patches::plan` cuts each hole along both axes and each reentrant corner, maps every face by an exact rational Coons patch and certifies every cell: all 24 corpus bodies, 1-11 patches after merging (today 1-358 blocks), every cell certified. Serialized as valid `native_nurbs_body_v1` bodies (1-11 parents, exact interfaces); split-edge STEP export closed for all 24 bodies, same volume as today in SolidCraft, 13-364 KB; not yet routed. | [Plan](plans/2026-12-05-few-patch-sections.md) |
| Ring planner, conforming (branch `claude/few-patch-sections`) | Owner model: at most four patches per hole through the contour corners, sides as single splines with C0 knots, one integer parametrization shared across interfaces. Default planner. 24/24 corpus bodies give conforming native bodies with every cell certified and the legacy volume in SolidCraft; 8-334 controls (degree 2 around circles, degrees harmonized per interface class). Single vertical treatments: 684/684 built. Edit chain in the library (`SectionHistory`) and in the plugin (`build-recipe planner=rings`, fillet/chamfer on vertical edges, replace by contact edge, undo/redo, save/reopen), validated in SolidCraft; provisional decision `decisions/2026-12-06-section-history-model.md` awaits owner approval. Sketch extrusions (`extrude`, `extrude-active-sketch`) also build ring bodies with curve-id lineage; off-grid corners and spline holes supported (certified dyadic approximation of curved spans). Cap contour treatments (fillet or chamfer of every edge of one contour on the top or bottom cap) are native on ring bodies: exact for lines and arcs, certified approximation (APPROX) for spline contours (validated on the owner's spline hole against SolidCraft's own fillet). Treatments of different contours of one cap face are independent (localized height per treatment, 3D certificates; any operations and sizes, either order). Host faces are design regions (knots are not host edges). Cap edits leave parents away from the treated contour byte-identical. Overnight 2026-12-07 (branch `claude/overnight-s3`, merged into `main` with S3 on 2026-12-07): exact three-fillet vertex (sphere, tests), edits report `embedded`/`repartitioned`, trusted replay of saved histories, full headless SolidCraft acceptance path with the shipped limits (fillet/chamfer in both orders, replacement, undo/redo, reopen + third edit, refusal); reference docs `docs/architecture/kernel-history.md`, `docs/math/constructions.md`, tutorials in `docs/tutorials/`; handoff `docs/reviews/2026-12-07-overnight-handoff.md`. Lot 2 resumed 2026-12-07 (same branch, contract §4d): the native operator `section_patches::edit_cap` edits a loaded `NurbsBody` without recipe or planner for lines, exact circular arcs (concentric offset on the homogeneous controls, rational parents) and polynomial splines (certified `offset_fit` directions, exact elevation, `offset_approximation` recorded), composes treatments of several contours of one cap on shared parents (S2 product map one edit at a time, both orders give the same parents), and `NativeHistory` replays native edits for replacement/removal (in memory). The 3D certificate separates a proven fold (exact negative Jacobian point) from an inconclusive proof: the owner part's mixed case on the base plan is a proven fold. Plugin payload: `edit_engine` + `partition_change`; trusted replay bound to a SHA-256 digest of the certified body and its validation context. S3 integration (same day, decisions D-S3.1 to D-S3.3 approved, `decisions/2026-12-07-native-history-storage.md`): the plugin drives `NativeFeature` (immutable sidecar revisions `native_feature_v1` in the companion folder, reference `native_feature_ref_v1` in the STEP, reopen without the planner); in SolidCraft (headless, shipped limits) both reference scenarios run every cap edit as `native_parent_edit` (fillet/chamfer, replacement, undo/redo, reopen + new edit, outline chamfer 6 mm), 8-25 s per command instead of 16-31 s; reported section rebuild after a proven fold implemented (D-S3.2). S3 closing brief (same day): native feature UUIDs claimed in the companion folder and bound on first edit (no host entropy; tested on independent documents, pasted features, copies and moves); flat sidecar names `native-<uuid>-<digest>.json` (the desktop host does not create folders: found by the GUI reception); certificates, fits and split-edge STEP export about twice as fast with byte-identical bodies, so the reported rebuild on the user design runs in 10.8 s within the shipped limits; desktop GUI reception passed (screenshots in `docs/figures/s3-gui/`); saved documents audited against their sidecars (`scripts/check_native_feature_document.py`). Report `docs/reviews/2026-12-07-s3-integration/README.md`; S4 draft `plans/2026-12-07-s4-features-after-treatments.md`. Open: rational non-circular curves, engine indicator not shown by the desktop window, parent interfaces shown as host edges on planar caps, plan pinning (`docs/blockers/2026-12-07-base-plan-pinning.md`), partial cap contours; paused: large facing treatments, P5. Open: partial cap contours, cuts on ring bodies, sketches on planes other than origin XY. Host orientation diagnosis (2026-12-08): the STEP writer reused `ADVANCED_FACE.same_sense` as `FACE_BOUND.orientation` after `split_raw_faces` had already oriented the loop. The direct rectangle STEP reproduces 3 repairs; the D10 STEP reproduces 22. The correction writes the outer loop as `FACE_OUTER_BOUND .T.` and leaves surface senses unchanged; SolidCraft imports both with no orientation repairs, and Open CASCADE validates closed solids with the same direct D10 volume. The owner waived the graphical gate for this serialization-only correction; commit `2a646de` was fast-forwarded into `main` from `6946719` on 2026-12-08. Active STEP publications were regenerated with unchanged native models and recipes; the GUI reception is deferred to the next functional milestone. See the qualification update below. Split-edge exports write planar faces as planes (no host "needs repair" on flat cap corners). Integration checks 2026-12-06 on `claude/few-patch-sections`: `make check` passes; `make check-published-geometry` fails in `check_gallery_geometry.py` (`bench_poly_seeded_convex_20`, model mismatch at `$.blocks`), identically with the CLI of `origin/main` `1658af9`: pre-existing, not caused by this branch. | [Plan](plans/2026-12-05-few-patch-sections.md) |
| Other section and interchange work | One-sided curved section loops have a qualified planner. Design-face export and direct records have family- and host-specific limits. Compatibility readers remain available. | [Curved sections](capabilities/curved-sketch-sections.md), [design topology](capabilities/design-brep.md), [legacy treatments](capabilities/edge-treatments.md) |

Use the [construction guide](rtd/reference/kernel-philosophy.rst) and
[parent contract](capabilities/native-nurbs-volumes.md) for the distinction
between a persistent volume, a knot span, a temporary Bézier cell and a
design entity. CI is manual. Use [the validation tiers](validation.md) for
development and milestone qualification. Prior measurements and superseded
host workflows remain available in the
[dated status snapshot](https://github.com/jeffwitz/SolidCraftTrivariate/blob/c6809c4417649146849b8a02f43c449baa9dfad7/docs/STATUS.md).

The optimized native transaction on the previously captured adjacent chamfer took
3.80 s warm on one performance core: 3.42 s for input replay, 0.055 s for
input projection/export, 0.317 s for construction, certification and output
projection, and 0.006 s for output export. The previous transaction sequence
took 18.97 s under the same benchmark. The resulting model JSON was identical.
The desktop operation took 18.47 s. These are measurements of individual
workflows. Reproduce the kernel breakdown with
`cargo run --release --example native_edge_timing`.

The aperture/perimeter sweep passed all 50 seeded stocks: 600 accepted
edits, 50 exact replays and 100 atomic refusals. A further 50 profiles with
nonuniform positive weights and independently varied tangent lengths passed
their upper fillet or lower chamfer, analytical volume comparison and replay.
The larger-first adjacent chamfer and the exterior fillet following a lower
lip fillet have separate regressions. Signed world-axis placements are checked
against the complete transformed parent nets. Sizes outside the certified
collar and junctions involving intersecting fillets remain outside this
qualification. See [the reproduction commands](validation.md#native-aperture-and-perimeter-checks).

The compatibility constructor for a noncircular Pythagorean-hodograph bore
still refuses an exact residual net with `ArithmeticOverflow` at 1/8 mm,
reproduced on the unchanged integration base. Its dedicated positive test
remains red. The independent volume check for the outer circular stock now
balances severely unequal weights on linear rational axes by an exact
reparameterization; both outer-rim operations pass at the original tolerance.
See [the original residual diagnosis](cad/curved-edge-checkpoint/README.md#noncircular-ph-residual-representation).

## Fixed owner decisions

| ID | Decision |
|---|---|
| D1 — ownership | The kernel owns native bodies. The plugin refuses host construction, including host Booleans with native tools. Mechanical solves require a native body. |
| D2 — approximation | Certified approximation defaults to `APPROX = 1 µm`. It is configurable per request. A value above 10 µm requires an explicit request field. |
| D3 — persistence | Store the native operand in a sidecar in the document companion directory, keyed by host feature identity and content hash. STEP carries only the key and hash. Continue reading legacy STEP-comment operands. |
| D4 — geometry before analysis | Boundary-parametric singularities, including collapsed rows, rails, edges, vertices and complete faces, are admissible when physical geometry is certified: target error, exact interfaces, closed shell, full material coverage, and no fold, reversal, self-intersection or overlap. No strict positive Jacobian is required on the entire closed parameter domain and singularities are not limited to contact rails. Record their locus. IGA qualification is deferred and is not a CAD-construction gate. Prefer existing supports and fewer logical volumes; do not repartition solely for deferred simulation. See [decision](decisions/2026-11-30-cad-first-singular-geometry.md). |
| D5 — order | Qualify lines and circular arcs first, certified offsets of general rational curves next, and vertex junctions last. |
| D7 — no backward compatibility | During development, stored formats, native operands and histories carry no compatibility obligation; change them directly and regenerate fixtures. See [decision](decisions/2026-12-05-no-backward-compatibility.md). |
| D8 — treatment supports first | The section planner reserves the supports needed by edge treatments before partitioning the rest; automatic constructions may be reorganised; capacity comes before the block count. See [decision](decisions/2026-12-05-planner-treatment-supports.md). |
| D9 — native feature storage | Flat immutable sidecar revisions `native-<uuid>-<sha256>.json`, identity claims in the companion folder, binding on first edit and controlled duplication; uniqueness per companion folder only; no clock or random permission; orphan cleanup deferred, never automatic while a revision may be referenced. See [decision](decisions/2026-12-07-native-history-storage.md). |
| D10 — S4 fallback and clearance | A feature after treatments that cannot be built locally may fall back to a section rebuild reported `section_rebuild` (never `native_parent_edit`), only when every earlier operation is kept and replayed, the result is certified, selections stay coherent and geometric independence from the treated surfaces is proven (cuts meeting a fillet surface are excluded); a failed replay refuses atomically. No fixed clearance width: a certified positive separation between the new feature (with quantization and approximation uncertainty) and the supports that must be preserved. |
| D6 — persistent NURBS parents | Preserve the useful knot-placement strategy. Knot refinement and Bezier extraction must not split logical volumes. Make NURBS parents authoritative; compare differently refined faces through temporary common refinement. A persistent split requires an explicit geometric/topological reason and lineage. See [decision](decisions/2026-12-01-native-nurbs-parents.md) and [migration contract](capabilities/native-nurbs-volumes.md). |
