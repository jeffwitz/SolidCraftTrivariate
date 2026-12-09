# G+Smo h0 bundle readback

**Type:** preflight validation for the frozen S5.1 comparison claim  
**Candidate:** `luna/gismo-elasticity-interoperability`  
**Scope:** parse and validate the frozen `x64_y64` h0 q16/q32 bundles; no mechanics assembly or solve.

The pinned FieldCraft driver accepted both bundles in `--validate-only` mode.
It checked the G+Smo XML, patch and interface counts, analysis dimensions,
boundary identities, source and sidecar hashes, and the actual mapped C0 trace
pairs. Each output records `solver_invoked=false` and
`mechanics_assembled_or_solved=false`.

| Quadrature | Command result | Validation output SHA-256 | Checks |
|---|---|---|---|
| q16 | passed, exit 0 | `72361df82553ecfe74f695d3e2edfd1b74e04c0c69d3817fb7face64dfbcc4dd` | 10 patches, 11 interfaces, 171 scalar / 513 vector DOFs |
| q32 | passed, exit 0 | `27fda20684089afb5c4440b48c0d68c50c664abd5411aa5074a9cf2035d0b981` | 10 patches, 11 interfaces, 171 scalar / 513 vector DOFs |

Both outputs identify G+Smo `0cf223f37f1ccb367dd7253937cee01c22ef881e`,
the expected q-specific quadrature order, and the same geometry XML hash
`e3c95855cc893c2d1c0924d99c46f2132dc96810a9fa500b75aea5a85fb1c5c2`.
The driver SHA-256 was
`7154ae0dee3ffd323341da8b9208a99840a8acc4c83acf2f88e6eaf249c1b71e`.

Reproduce the input-only checks with the pinned build and the q16/q32 bundles:

```sh
fieldcraft_elasticity --bundle BUNDLE_Q16 --quadrature-order 16 \
  --output q16-validation.json --validate-only
fieldcraft_elasticity --bundle BUNDLE_Q32 --quadrature-order 32 \
  --output q32-validation.json --validate-only
```

The captured outputs are [q16](q16-validation.json) and
[q32](q32-validation.json). This preflight does not qualify an elasticity
solution and does not authorize the cross-solver pilot. That pilot remains
blocked pending a committed authorization, final binary/environment pins,
and the independent result-comparison gate.
