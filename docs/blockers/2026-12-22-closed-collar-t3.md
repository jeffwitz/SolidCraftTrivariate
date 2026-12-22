# T3 stops while encoding a noncircular PH collar

Capability triage · 2026-12-22 · issue #28. Integration on hold. **Failed**,
not running, not waived. Keep the original assertion and requested 1/8 mm.

## Evidence

`make check-full VALIDATION_NO_CACHE=1` on `bcfce3e66ca63d3de7cd77b69f6d8af60617b9bd`
started at 13:33:05 and exited **2** at 16:22:45 CET. The `edge_treatment_curved`
integration binary reported eight passes, one failure. Later suites have no
verdict. `12040f93` has identical `src/` and the same test but was not itself
qualified by that run. Local receipt: `~/solidcraft-artifacts/recovered-capabilities/`
(`t3.log`, `t3.exit`). The validation log key starts with `e02e0bc640179d3f`.

Narrow reproduction, from the repository root:

```sh
cargo test --locked --offline --test edge_treatment_curved \
  noncircular_ph_nurbs_rim_uses_its_true_perimeter_and_curvature -- --exact --nocapture
```

The original T3 debug test executable also failed alone (exit 101).
The independent area check passes. The [whole-body test](../../tests/edge_treatment_curved.rs)
first requests the **chamfer** (`fillet=false`). It stops at construction:
`ArithmeticOverflow: closed curved collar: Construction(ArithmeticOverflow)`.
It never gets to the fillet iteration or that test's downstream volume checks.

A debugger breakpoint on the first `map_err` closure in
[`curved_band::oriented_piece`](../../src/edge_ops/curved_band.rs) hit while
converting `encode_homogeneous_q`'s error. Stack, caller to callee:
`apply_closed_cap` → `assemble_closed_collar` → `replace_column` →
`ruled_extrusion` → `oriented_piece`. This is not a sampled Jacobian failure.
The [station retry](../reviews/2026-12-22-construction-routes/README.md#separate-two-bend-storage-witness)
is a different caller. Neither changing station angles nor caching interface
extractions repairs this test.

## What remains

The [earlier diagnosis](../cad/curved-edge-checkpoint/README.md#noncircular-ph-residual-representation)
found oversized reduced residual nets and an unqualified projective prototype.
The current trace establishes the ruled encoding site; it is **not** a new
measurement of how many nets overflow. The encoder already removes a common
scalar. Multiplying the entire net by another scalar cannot help. Investigate
an exact, common, positive change of radial parameter derived from the data,
not a gauge copied from the old example. Prove matching complete traces,
orientation, coverage, provenance and representability after reduction.
A representation change would require separate owner review. Never silently
round physical controls or treat the archived patch as qualified.

Keep both operations, independent material checks, generated and transformed
controls and refusal atomicity. Run the focused test, then T2 and publication,
then a fresh full T3 on the actual integration candidate; a passing focused
test does not clear this hold. No owner decision is needed for diagnosis.

## Follow-up, 2026-12-22

[Whole-family alternate radial coordinates](../capabilities/compact-ruled-collars.md)
resolve the focused failure without changing the oracle or format. This does
not change the historical exit status or clear the full integration hold.
