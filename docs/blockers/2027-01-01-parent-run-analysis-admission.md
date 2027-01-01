# Parent-run bodies are not admitted by `column-elasticity`

**Stopped on 1 January 2027.** Contiguous occupied height intervals now lift
to one exact NURBS parent per maximal run, with internal degree-one height
knots. Structural body tests pass, but the requested mechanical checks cannot
start with the current standalone solver.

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
`lever_tangent_top`. Each solver command returns the same error before
assembling or solving a mechanical problem:

```text
Error: "expected unit parameters and linear height"
```

No residual, energy or displacement was produced. No solver code was changed.

## Cause and next step

`column-elasticity::mesh::height` requires the NURBS parameter domain on all
axes to be `[0, 1]`, while the layered-section lift currently stores physical
height values as axial knot parameters. The body is geometrically valid, but
it does not satisfy this solver input contract. A possible builder-side
parameterization is an exact affine map of the axial knot values to `[0, 1]`
while retaining the physical heights in the control points. That preserves
the physical extrusion but has not been implemented or qualified. The
alternative is a separate generic solver capability for non-unit axial
parameter domains.

The requested mechanical admission remains blocked until one of these
general contracts is implemented and both public solve commands pass with
residual below `1e-8`. Do not report the mechanical gate as passed.
