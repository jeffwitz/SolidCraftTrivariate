# U1 — A shared native straight sweep

For one optional circular upper-edge treatment on this base, see
[U1R](local-rim-surgery.md). Such revisions are no longer product sweeps;
use `rim_spans`, never a product `sweep_view` of the bare stock.

Kind: Capability. First opt-in slice of [U0](../decisions/2026-12-20-single-compiled-volume.md).
No plug-in or default builder switch. No new schema. No timing or accuracy claim.

* Input: one complete, untreated `sketch_layers_v2` in the sketch frame,
  uncut or with one through or blind removal from the top. Use the existing
  [rail, disk and annular predicates](recipe-sweep.md), exact on quantized
  input. Geometric policy independent of job: up to 4096 spans, positive
  weights and strict determinant on every closed local cube, spectral
  condition bound 50. Retain the constructive cover proof separately.
* One `native_nurbs_body_v1` with **one parent per section chart**, exact
  axial knots, oriented parent interfaces, exterior design regions and source
  lineage. The wall below a blind floor is internal. Prove exact recovery of
  every certified map by extraction. No tolerance or approximate path.
* A compiled `native_feature_v1` holds the definition and one body. Check
  replay, reject inconsistent context, identity, body, or later edits. Replace
  a complete definition atomically. No implicit ring planning. Derive STEP
  and the mechanical integration view from these parents. Solver limits
  apply only after construction. A budget refusal publishes no partial view.
* Refuse unsupported recipes, insufficient proofs, unrepresentable exact
  storage and unsupported operations. No general surface picking, host edit
  migration, mixed elements, THB or analysis accuracy implied.
* Qualification: at least 50 seeded admitted cases with independent checks,
  transformed controls, refusals and atomicity, persistence, native STEP,
  extraction and mechanical integration. Keep legacy routes under test.

## Representation and selection

Use `NativeFeature::compile_sweep(uuid, recipe)` and
`feature.recompile_sweep(recipe)` for a complete replacement with the same
UUID. `NativeFeature::new` remains the incremental constructor. `sweep_view(n)`
returns `None` for unmigrated histories, `Some(Err(...))` on extraction
failure or insufficient budget, and otherwise exact temporary spans in
parent order. The existing feature and section replay contexts discriminate
this policy. Loading a compiled feature rebuilds it **once** for verification,
compares the complete serialized value, and retains the one verified `Arc`
shared with its native history. No geometry cache from the old builder. This
is not a fast-load claim. The recipe and materialized body both persist.

First try the original uniform station policy (first admissible count 4–16).
If none fits, use four spans on each full-height column and the nearest
**interior index** to `4 f/H` (lower index on ties). Set its physical height
to the exact floor `f`. Space the stations uniformly within each of the two
runs; shorten disk columns at `f`. Certify each distinct step on the closed
unit cube; translations only change the z numerator. C¹ derivative sharing
uses equal steps within runs; C⁰ at the station and across vertical joins.
A failed certificate is not a request to move the floor. Search only the
existing section candidates. Reject candidates whose exact complete native
lattices cannot be encoded; this can select another certified correspondence
without changing the original design curves. Never fit the support.

Store a quadratic axial spline with endpoint multiplicity three and interior
multiplicity two at each normalized physical station. Exact extraction must
reproduce all certified homogeneous coefficients after removing one positive
constant gauge per span. Compare every full or partial interface and check
oriented coverage with the native body validator. The condition bound applies
to the extracted unit cubes, **not** to the whole multispan parent parameter
box. For each exposed lateral face, `metadata.sketch_clock` maps its local
section coordinate `t` to `a + (b-a) L t / (1-t+L t)`, where `endpoints` gives
`a,b` in original knots and `ratio` gives `L`. Ordered endpoints can decrease.
Do not treat this as an affine source domain. Parent IDs are local to the
compiled revision; no guarantee of stable parent numbers across edits.

The `physical-grid-cells --recipe` stream annotates each span with its
native parent. The solver uses local heights for volume, gradients and
readback. `result.json` carries `native_sweep_spans`, input and extraction
hashes and the field, **not** `recipe_columns` or a second set of controls.
Readback requires the matching feature, job and release helper; verify the
re-extracted stream before evaluating the field. Raw sketches and old
constructors still use the separate `recipe-sweep` view. The C5 research
partition is not migrated. See the [guide](../rtd/how-to/prepare-sweep.rst).

## Reproduction

Use the existing recipe solver dependencies, plus OCCT development libraries
for the independent one-valid-solid, one-shell, volume and centroid checks.
Readback is numerical QA, not the geometry proof. In a Linux checkout with
Debian OCCT 7.6:

```sh
cargo build --release --locked --offline --example compiled_sweep \
  --example physical-grid-cells --example solve_polynomial_native \
  --example native_mechanics_witness
cargo test --release --locked --offline --test canonical_sweeps
mkdir -p build
c++ -std=c++17 -isystem /usr/include/opencascade tests/references/compiled_sweep_step.cpp \
  -o build/sweep-occt -lTKSTEP -lTKXSBase -lTKTopAlgo -lTKBRep -lTKG3d -lTKMath -lTKernel
SCT_SWEEP_OCCT="$PWD/build/sweep-occt" SCT_SWEEP_FULL=1 OPENBLAS_NUM_THREADS=1 \
  python -m unittest discover -s tests -p test_canonical_sweeps.py
```

Without `SCT_SWEEP_FULL` use three generated cases. Without `SCT_SWEEP_OCCT`
the STEP smoke check is not independent qualification. The tests also cover
rotated, translated and rescaled sketch frames, the archived spline, reversed
rational clock, replay mismatch, budget boundaries, exact parent slicing,
rejected edits and the mechanical force and volume of a nonuniform pocket.
