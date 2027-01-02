# Parent-run bodies and partial-height trace admission

**Resolved by PR #430 on 2 January 2027.** The column-elasticity solver now
assembles exact strong partial-height traces for normalized parent-run bodies.
The original `rod_tangent` and `lever_tangent_top` cases solve with relative
residual and sampled trace jump below `1e-8`; no weak coupling is used. Their
parent counts are 20 and 21. The original 1 January refusal and reproduction
are preserved below as history.

## Original reproduction (before PR #430)


Build the two public bodies and run the standalone solver at 20 mm:

```sh
cargo run --locked --offline --example build_rounded_layered_body -- \
  tests/fixtures/rounded_planar_layered_body/rod_tangent.blocks.json \
  tests/fixtures/rounded_planar_layered_body/rod_tangent.layers.json \
  /tmp/layered-final-rod
cargo run --locked --offline --example build_rounded_layered_body -- \
  tests/fixtures/rounded_planar_layered_body/lever_tangent_top.blocks.json \
  tests/fixtures/rounded_planar_layered_body/lever_tangent_top.layers.json \
  /tmp/layered-final-lever
cargo run --manifest-path tools/column-elasticity/Cargo.toml --locked --offline -- \
  20 /tmp/layered-final-rod.body.json
cargo run --manifest-path tools/column-elasticity/Cargo.toml --locked --offline -- \
  20 /tmp/layered-final-lever.body.json
```

The builders report 20 parents for `rod_tangent` and 21 for
`lever_tangent_top`. The parent parameter domains are `[0, 1]` on all axes;
physical z coordinates remain in the control points and are affine in the
normalized axial knots. The solver gets past its unit-domain and linear-height
checks, then returns this error before assembling or solving a mechanical
problem:

```text
Error: "expected full vertical overlap"
```

No residual, energy or displacement was produced. No solver code was changed.

## Cause of the original refusal

At the time, the generic options were to teach the solver to assemble exact
partial-height traces, or to split parent runs at shared-interface transition
heights so every link covers its full overlap. PR #430 implemented the first
option; the second was not needed for these public bodies.

## Resolution

The complete T3 run on the merged solver passed all 19 suites, including all
62 `column-elasticity` library tests. See [run 53279928935](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/53279928935).
