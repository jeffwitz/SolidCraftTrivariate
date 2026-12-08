# S4 STEP sewing review

Date: 2026-12-08. Candidate branch: `luna/s4-export-integration`.
Baseline: `54e660e656bad832c44968b9fc9a3f2742855281`.

## Result

The D10 cut-plus-chamfer STEP failure is fixed in the candidate. The
`NurbsBody` is unchanged by export. Exact monotone rational straight edges
are represented as degree-one segments in the derived boundary shell and
subdivided at exact foreign vertices. Existing non-manifold checks remain
active. The native D10 path completed in headless SolidCraft, and the final
STEP imported as one closed solid in both SolidCraft and FreeCAD/OCCT.

The change does not claim that every STEP or every edge class is qualified.
The exact canonicalization admits positive-weight rational Bezier edges
whose Euclidean controls are exactly collinear and ordered monotonically
between distinct endpoints. Curves remain curves; collinear backtracking,
degenerate edges and canonical integer overflow are refused.

## Baseline and diagnosis

On the baseline, the ignored regression
`rebuilt_hole_chamfer_exports_a_closed_split_edge_step` reproduced
`nonmanifold split boundary edge`. The NURBS body itself passed structural
validation. After a D10 cut and native chamfer, one parent described a shared
vertical straight edge with non-affine rational parameterization, while its
neighbour represented the same physical edge with an intermediate vertex.
The old `linear_form()` accepted only equal weights and equally spaced
controls, so it did not subdivide that edge and the two boundary loops did
not share the same edge pieces.

## Exact segment proof and sewing change

`src/nurbs_body/straight_segment.rs` converts each homogeneous control to an
exact rational Euclidean point. With positive weights it checks exact
collinearity against the endpoint direction and computes every longitudinal
control coordinate `lambda_i`. It admits the edge only when the coordinates
are nondecreasing in `[0,1]`; the positive rational Bernstein basis then
traces the segment without reversing. A shared exact homogeneous encoder
produces the canonical degree-one representation. No floating tolerance or
rounding is used.

`split_shell::sew()` uses that representation only for edge topology. It
orders interned foreign vertices by their exact segment parameter, splits
the canonical segment at those parameters, and pairs the resulting pieces
with the opposite coedges. Non-straight curves keep their original boundary
controls. A collinear curve that backtracks returns a typed export error
rather than being flattened. The face surfaces, parent controls, knots,
design regions, interfaces and persistent parent IDs are not changed.

## Regression coverage

- `src/nurbs_body/straight_segment.rs`: 6 unit tests for affine, uneven
  polynomial, rational and oblique lines; reversed traversal; degree and
  homogeneous-gauge invariance; curved, backtracking and degenerate inputs;
  invalid weights and storage overflow.
- `tests/step_rational_straight.rs`: 8 active tests for exact rational
  T-junction sewing with two or three foreign vertices, parent/face order
  invariance, a genuinely curved boundary, an off-interface vertex, and a
  true three-use non-manifold edge.
- `tests/s4_cut_fallback.rs`:
  `rebuilt_hole_chamfer_exports_a_closed_split_edge_step` is active. It
  exports before and after chamfer and compares the complete body before
  and after each export.
- `tests/s4_nonstar_ring.rs`: the seeded campaign now checks export after
  each accepted cut and each accepted follow-on chamfer; every successful
  export leaves its NURBS body unchanged.

## Validation results

All commands below ran on the integration worktree. Cold compilation is
included in the reported command wall time unless stated otherwise.

| Command | Result |
|---|---|
| `cargo test --profile iter --locked --offline --lib straight_segment::tests -- --nocapture` | 6 passed; 153.70 s total, including cold test compilation. |
| `cargo test --profile iter --locked --offline --test step_rational_straight --test s4_cut_fallback -- --nocapture` | 8 STEP tests passed; 4 D10/fallback tests passed, 1 full campaign ignored; 220.73 s total. The D10 test file's runtime was 89.76 s. |
| `cargo test --profile iter --locked --offline --test s4_nonstar_ring generated_spline_ring_cuts -- --exact --nocapture` | Passed: 22 cuts accepted, 17 follow-on chamfers accepted and exported; 88.75 s test runtime, 198.88 s total. |
| `cargo test --profile iter --locked --offline --test s4_nonstar_ring generated_spline_ring_cuts_full -- --exact --ignored --nocapture` | Passed: 66 cuts accepted, 53 in sub-boxes; 6 coefficient-storage refusals; 53 follow-on chamfers accepted and exported; 13 documented fold/elevation/integer refusals. All 119 successful cut/chamfer exports passed. Test runtime 290.23 s. |
| `cargo test --profile iter --locked --offline --test s4_nonstar_ring -- --nocapture` | Complete file: 4 passed, 2 ignored; 91.10 s. |
| `CHECK_PLUGIN=1 make check-integration` | Exit 0. Includes native policy, format, targeted library tests, fast Rust subset, three T2 geometry sweeps, replacement, atomicity and 47 plugin tests (1 ignored). The wrapper reported 3680.72 s total. Validation receipts record 6.88 s format, 155.17 s library, 109.39 s plugin boundary, 197.21 s Rust subset, 9.75/17.21/11.06 s T2 sweeps, 0.31/0.93 s replacement/atomicity and 16.77 s plugin suite. The remaining wall time occurred outside those recorded command durations and is not attributed to test execution. |
| `make check-published-geometry` | Exit 0 in 468.37 s: 38 geometry parity checks, 67 fresh gallery builds/audits/STEP exports, 301 downloads checked, and 243 recipe replays passed. |
| `cargo fmt --all -- --check`, `git diff --check`, `make check-native-plugin-policy` | Passed. |

The baseline reproduction and detailed host command timings are in
[host-preparation.md](host-preparation.md) and
[host-acceptance.md](host-acceptance.md). The validation tier was run before
the added T3 export assertions; those assertions then passed in both T1 and
T3. No production code changed after the integration tier. `make check-full`
was not run.

## SolidCraft and independent STEP readback

The isolated headless run performed native extrusion, a 1 mm spline-hole
fillet, a radius-1 mm D10 cut at `(3,3)`, a 0.25 mm chamfer of the new hole,
an atomic near-miss refusal, replacement of the first fillet by 0.75 mm,
undo/redo, save/reopen, native sidecar audits, STEP export and readback.
The native feature engine remained `native_parent_edit` for the fillet and
chamfer; the cut reported `section_rebuild` with reason
`through_cut_parent_treated`. All 12 parents were retained through
replacement. The native-volume oracles passed.

SolidCraft re-imported the exported STEP as one closed body at
`6953.235295930863 mm^3`. FreeCAD Part / Open CASCADE read the same file as
one valid closed solid in one shell at `6953.235278044958 mm^3`; relative
volume difference is `2.58e-9`, inside the existing `1e-6` relative STEP
envelope. Export SHA-256:
`cdb14eb53feb883986ac3580117ccf700ae2411d8e0c735d2a5e6fae937db8c0`.

A separate `solidcraft --new-instance` window opened the saved final
document with the trivariate commands loaded. The screenshot
[s4-d10-gui.png](s4-d10-gui.png) shows the filleted spline opening and
chamfered D10 hole. This GUI pass inspected the saved document; edits,
replacement, undo/redo and save/reopen were exercised headlessly.
SolidCraft reported an import warning for 22 repaired face orientations
because loops disagreed with `same_sense`. The warning remains visible and
is not claimed to be fixed here. The owner's live instance was not used.

Artifact hashes, versions, package limits and full timing tables are in
[host-acceptance.md](host-acceptance.md). The shipped WASM limits were not
changed.

## Scope and next action

The boundary-only repair is exact on quantized parent coefficients and adds
no approximation. It does not qualify arbitrary curved T-junctions,
backtracking straight parameterizations, or unrepresentable canonical
segments. The GUI run was a smoke inspection, not a second GUI-operated
transaction. The isolated package uses the production code from the sewing
candidate; the final branch also activates the regressions and carries
documentation and test-only export assertions.

Candidate code is pushed on `luna/s4-export-integration`. `main` remains at
the baseline. Recommendation: review and merge this branch as one STEP
sewing capability fix; do not broaden the claim beyond the class and host
scenario above.
