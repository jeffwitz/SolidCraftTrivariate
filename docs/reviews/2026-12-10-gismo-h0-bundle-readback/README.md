# G+Smo h0 bundle readback

**Type:** preflight validation for the frozen S5.1 comparison claim  
**Candidate:** `luna/gismo-elasticity-interoperability`  
**Scope:** parse and validate the frozen `x64_y64` h0 q16/q32 bundles; no mechanics assembly or solve.

The rebuilt, pinned FieldCraft driver accepted both bundles in `--validate-only`
mode. It checked the G+Smo XML, patch and interface counts, analysis
dimensions, boundary identities, source and sidecar hashes, and the actual
mapped C0 trace pairs. Both outputs explicitly record
`solver_invoked=false` and `mechanics_assembled_or_solved=false`.

| Quadrature | Result | Validation output SHA-256 | Checks |
|---|---|---|---|
| q16 | passed, exit 0 | `740a2b7850c10715dd5f0886178ce523e8bdc2958a5e49c0163276953a32521f` | 10 patches, 11 interfaces, 171 scalar / 513 vector DOFs, 99 canonical C0 pairs |
| q32 | passed, exit 0 | `5ac686652b4924761bda2b464982dc7ee185b741f03ea2e276465e83c37ca744` | 10 patches, 11 interfaces, 171 scalar / 513 vector DOFs, 99 canonical C0 pairs |

Both outputs identify G+Smo `0cf223f37f1ccb367dd7253937cee01c22ef881e`,
the expected q-specific quadrature order, and the same geometry XML hash
`e3c95855cc893c2d1c0924d99c46f2132dc96810a9fa500b75aea5a85fb1c5c2`.
The rebuilt driver SHA-256 is
`be139f72b6c1b7c98589d03ed661f9f990c28560c4f39b5e19103d4aafde172a`.
The outputs are [q16](byte-exact-q16-validation.json) and
[q32](byte-exact-q32-validation.json). Each records the exact process argv;
its authorization and pilot sequence hash fields are null in validation-only
mode.

The environment was captured after the final Rust and C++ pilot binaries were
built, from a tree whose production sources, plugin sources, and `Cargo.lock`
match frozen revision `8f9639ebc8ab888918dc3722b052476c25911287`. The current
capture has raw file SHA-256
`14ca2890b0f2fbd0166d27a5a14ee5a9631cdce927bcd4b24fc70afb9d1d1986` and
embedded manifest SHA-256
`eec1f427cc34e20cc2405c78f15f8ac7c6047dc1b397ed059ce559005ec7466d`.
The environment check compares exact pinned inputs and binaries while treating
later evidence-only root commits as metadata; the campaign source hashes and
frozen production tree remain exact.

The capture records host affinity and thread-environment mismatches, while the
verified wrapper applies the protocol's affinity and thread variables only to
child processes. It did not change the host governor. The capture itself does
not authorize execution; the separate, committed pre-run gate records the
owner's authorization and limits it to this h0 q16/q32 pilot. No timing or
corpus run is authorized by that record.

Reproduce the input-only checks with the pinned build and bundles:

```sh
/tmp/sct-gismo-frozen-pilot-cmake/fieldcraft_elasticity \
  --bundle /tmp/sct-gismo-frozen-pilot-bundles/q16 \
  --quadrature-order 16 \
  --output byte-exact-q16-validation.json --validate-only
/tmp/sct-gismo-frozen-pilot-cmake/fieldcraft_elasticity \
  --bundle /tmp/sct-gismo-frozen-pilot-bundles/q32 \
  --quadrature-order 32 \
  --output byte-exact-q32-validation.json --validate-only
```

The preflight does not qualify an elasticity solution. The separate authorized
q16/q32 pilot and its comparison report are recorded independently.
