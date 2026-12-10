# G+Smo h0 bundle readback

**Type:** preflight validation for the frozen S5.1 comparison claim  
**Candidate:** `luna/gismo-elasticity-interoperability`  
**Scope:** parse and validate the frozen `x64_y64` h0 q16/q32 bundles; no mechanics assembly or solve.

The pinned FieldCraft driver accepted both bundles in `--validate-only` mode.
It checked the G+Smo XML, patch and interface counts, analysis dimensions,
boundary identities, source and sidecar hashes, and the actual mapped C0 trace
pairs. Each output records `solver_invoked=false` and
`mechanics_assembled_or_solved=false`.

| Quadrature | Result | Validation output SHA-256 | Checks |
|---|---|---|---|
| q16 | passed, exit 0 | `efb2178c52a6cb2c493a0197007b57d3b73aeb44340ad205da34bc6bb7028932` | 10 patches, 11 interfaces, 171 scalar / 513 vector DOFs, 99 canonical C0 pairs |
| q32 | passed, exit 0 | `02d28791e4226c9891dc96fdc0c7f938b4354fae654520d42474804154af99ee` | 10 patches, 11 interfaces, 171 scalar / 513 vector DOFs, 99 canonical C0 pairs |

Both outputs identify G+Smo `0cf223f37f1ccb367dd7253937cee01c22ef881e`,
the expected q-specific quadrature order, and the same geometry XML hash
`e3c95855cc893c2d1c0924d99c46f2132dc96810a9fa500b75aea5a85fb1c5c2`.
The rebuilt driver SHA-256 is
`c649ac374b90c61bc43247b8a7215b7a5f23cbd1ccacdf331405c5dbc11437d3`.
The new output artifacts are [q16](frozen-source-q16-validation.json) and
[q32](frozen-source-q32-validation.json). Each records the exact process argv;
its authorization and pilot sequence hash fields are null in validation-only
mode.

The environment was captured after the final Rust and C++ pilot binaries were
built, from a tree whose production sources, plugin sources, and `Cargo.lock`
match frozen revision `8f9639ebc8ab888918dc3722b052476c25911287`. The capture
records host affinity and thread environment mismatches, while the verified
wrapper applies the protocol's affinity and thread variables only to child
processes. It did not change the host governor. The capture itself does not
authorize execution; the separate, committed pre-run gate records the owner's
authorization and limits it to this h0 q16/q32 pilot. No timing or corpus run
is authorized by that record.

Reproduce the input-only checks with the pinned build and bundles:

```sh
/tmp/sct-gismo-frozen-pilot-cmake/fieldcraft_elasticity \
  --bundle /tmp/sct-gismo-frozen-pilot-bundles/q16 \
  --quadrature-order 16 \
  --output frozen-source-q16-validation.json --validate-only
/tmp/sct-gismo-frozen-pilot-cmake/fieldcraft_elasticity \
  --bundle /tmp/sct-gismo-frozen-pilot-bundles/q32 \
  --quadrature-order 32 \
  --output frozen-source-q32-validation.json --validate-only
```

The no-solve test command was:

```sh
python3 tools/gismo/test_fieldcraft_validate.py \
  /tmp/sct-gismo-frozen-pilot-cmake/fieldcraft_elasticity \
  /tmp/sct-gismo-frozen-pilot-bundles/q16 \
  /tmp/sct-gismo-frozen-pilot-bundles/q32
```

It passed and checked the readbacks, output immutability, malformed or
repeated CLI options, and that the pilot path refuses before bundle loading
when authorization is absent. This preflight does not qualify an elasticity
solution; the separately authorized q16/q32 pilot is reported independently.
