# Curved-edge oracle checkpoint, 2026-12-01

Work was paused for the native NURBS parent-volume architecture decision.
These files preserve the observed failures and independent reference work.
No qualification was run after the pause, and this checkpoint is not a claim
that the complete curved-edge test suite passes.

## Saved material

| File | Status and purpose |
|---|---|
| `outer-source.json` | Unchanged source used for the outer-circle volume diagnosis: radius 5, center `(7,-3)`, height 8. |
| `outer_source_probe.rs` | Source of the temporary source-generation probe. No binary is retained here. |
| `outer-circle.command`, `.log`, `.status` | Durable public-test failure. Exit status 101. |
| `outer-source-quadrature.log` | Direct independent integration at orders 24, 32, 64 and 128. |
| `ph-source.json` | Unchanged source for the noncircular PH treatment request that returned `ArithmeticOverflow`. |
| `ph_source_probe.rs` | Source of the temporary PH source-generation probe. No binary is retained here. |

The probe source files are diagnostic records, not installed production tools
or automatic test targets.

## Outer-circle diagnosis

The exact expected source volume is `200*pi = 628.3185307179587 mm^3`.
The raw tensor Gauss results are:

| Order | Volume (mm^3) |
|---|---:|
| 24 | 100.00209999753315 |
| 32 | 100.00369599235621 |
| 64 | 100.01455988133974 |
| 128 | 100.05779013017376 |

The profile cells have radial homogeneous weights around `132` to `144` on
one boundary and `24000000000` on the other. A thin parameter layer carries
most of the radial Jacobian. The direct fixed-order tensor oracle does not
resolve it. The treated result passed its absolute analytic-volume assertion,
but comparing its report to `volume_after - volume_before_raw` failed because
the raw source volume is under-integrated. No threshold or geometry was
changed. An independent representation-aware integral remains to be written;
that work stopped with the architecture change.

## Test and reference file readiness

All paths in this section are relative to the repository root.

| File | Checkpoint status |
|---|---|
| `tests/projective_trace.rs` | Complete regression source; all 3 tests passed on the working projective-trace change. |
| `tests/references/curved_rim_cases.rs` | Complete circle corpus generator and unchanged PH analytic witness. Reusable reference data and formulas. |
| `tests/references/curved_rim_boundary.rs` | Complete independent raw surface evaluator for circular normal-section diagnostics. Sampling is not a geometric proof. |
| `tests/references/curved_rim_oracle.md` | Complete derivations and honest checkpoint status, including the outer source limitation. |
| `tests/edge_treatment_curved.rs` | Work-in-progress integration suite. The 50 circle corpus passed; the whole-body PH and outer source-volume cases remain unresolved. Do not advertise the entire file as green. |
| `tests/references/curved_rim_step_oracle.py` | Partial, unexecuted OCP script. Missing reference-metadata writer and source/PH/repetition exports; not a validated STEP oracle. |

The named four-state circular-bore test passed in the first debug run. The
rational spatial-pose witness passed both treatments in a release run whose
final tool output was observed; no durable log was captured for that run.
The 50-case corpus has a durable log at `build/curved-edge/corpus.log`.
No source-domain orientation/subinterval test was written before the pause.

## Existing NURBS work available for reuse

This is a read-only code inventory, not a new implementation plan or gate.

- `src/spline_support.rs` already defines `TensorSupport` with three knot
  vectors, degrees, homogeneous controls, source-domain restrictions, positive
  gauges and continuity evidence. `recover_nurbs_strip_parent` preserves the
  source knots and checks exact replay and block restrictions. The current
  complete-parent recovery is limited to that strip family and a single
  affine cell; it is not a general editable geometry parent.
- `src/nurbs_tensor_assembly.rs` assembles compatible oriented Bezier cells
  into tensor-product NURBS networks and extracts their cells exactly.
  `assemble_cover` currently requires unit span intervals and generates
  uniform C0 knot vectors of interior multiplicity equal to degree. That
  adapter cannot simply be adopted as a source-knot-preserving parent.
- `src/gallery_patch_planner.rs` already selects compatible cell chains and
  pairs, records orientations and ownership, and delegates control-net
  reconstruction to the assembler. It operates on an existing cell complex.
- `src/nurbs_knot_reduction.rs` already removes exact degree-one axial knots
  while retaining source metadata and the original `analysis_knots`. Its
  existing unit tests cover nonuniform knots, a nonremovable plane,
  homogeneous mismatch, mapped physical axes and metadata preservation.
  This optional compaction is distinct from preserving the chosen source
  knot placement in the new geometry representation.
- `src/parent_field.rs::axis_rows` extracts exact Bernstein coefficients on
  an actual source-knot subinterval; its existing test explicitly checks
  nonuniform source coordinates and refuses a restriction crossing a knot.
  `src/extracted_space.rs` already separates geometry samples from the field
  basis. Those operations can remain internal consumers of parent geometry.
- `src/exact/nurbs.rs` supplies BigRational curve extraction through degree
  16 and records original source intervals. `src/nurbs_curve.rs` is a second,
  older checked-rational curve extraction path limited to degree 3. Neither
  is by itself a general persistent three-parameter geometry kernel.
- `src/pair_parent.rs` recovers a single Bezier parent from two exact
  restrictions, with orientation and gauge checks. Its existing tests cover
  unequal splits and swapped/flipped axes. It establishes a mathematical
  parent, not original feature provenance.
- `tests/references/nurbs_profile_lineage_oracle.py` independently evaluates
  original NURBS parameters using rational Cox-de Boor recursion.
  `tests/references/nurbs_space_oracle.py` includes independent de Boor
  evaluation and source-curve volume integration. They provide reusable
  independent checks for preserving source knots and parameter lineage.
- `tests/references/axial_knot_torsion.py` already evaluates compact geometry
  separately from the retained field knots. The recorded comparison under
  `docs/results/axial-knot-reduction/` is relevant evidence for that
  separation; it was not rerun during this checkpoint.
- `src/step_boundary.rs` exports the audited shell from face control nets.
  Its general spline surfaces currently use only endpoint knots on each
  Bezier face. The independent `multiblock_step_oracle.py` can still check
  shell validity and geometry, but fewer exported faces or full parent-knot
  preservation would require a separate export adaptation.

The persistent operator block type, `src/bracket.rs::BracketBlock`, still
contains only `id`, `degrees` and a Bezier homogeneous control net. Promoting
NURBS parents to the authoritative editable geometry is therefore a real
representation change, although substantial exact arithmetic, restriction,
provenance and oracle work can be reused. Bezier extraction can remain an
internal certification or integration representation without creating new
logical solids for every extracted span.
