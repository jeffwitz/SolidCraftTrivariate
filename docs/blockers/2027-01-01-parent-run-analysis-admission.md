# Parent-run bodies are not admitted by `column-elasticity`

**Stopped on 1 January 2027.** Contiguous occupied height intervals lift to
one exact NURBS parent per maximal run, with internal degree-one height knots.
The original parameter-domain rejection has been resolved by exact affine
reparameterization. A second solver admission check still blocks the requested
mechanical calculations.

## Reproduction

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

## Cause and next step

`column-elasticity::traces` maps each interface trace to physical z and
requires that trace to cover the full common height interval of the two
parents. Some exact shared faces in the parent-run body are represented by
separate internal height-span patches, so an individual interface trace is a
proper subinterval even though both parent volumes overlap across a larger
interval. The geometry and structural interface checks pass; the solver does
not admit this partial vertical interface layout.

The generic options are to teach the solver to assemble exact partial-height
traces, or to split parent runs at shared-interface transition heights so
every link covers its full overlap. The second may increase parent count and
needs its own generated and transformed qualification. This workstream stops
here and does not change the solver. No residual, energy or displacement was
produced; do not report the mechanical gate as passed.
