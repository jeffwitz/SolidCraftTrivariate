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
| q16 | passed, exit 0 | `8095a02f987bd99b101aebabe9e53483032244245ceb2ff751e22e61614edf2d` | 10 patches, 11 interfaces, 171 scalar / 513 vector DOFs |
| q32 | passed, exit 0 | `d89fc3d7dd0cb7b3c6783b6d3d465256f295cd9b0856e1d935fcb7a0b3b3a997` | 10 patches, 11 interfaces, 171 scalar / 513 vector DOFs |

Both outputs identify G+Smo `0cf223f37f1ccb367dd7253937cee01c22ef881e`,
the expected q-specific quadrature order, and the same geometry XML hash
`e3c95855cc893c2d1c0924d99c46f2132dc96810a9fa500b75aea5a85fb1c5c2`.
The rebuilt candidate driver SHA-256 was
`7094ea6557fdbed6df61febd14c424bcb1aa1809f79bf12770ef8783e518b536`.
The JSON now records the exact process argv; its authorization and sequence
hash fields are null in validation-only mode.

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

The candidate driver was rebuilt from the claim worktree with:

```sh
cmake --build /tmp/sct-gismo-final-build --target fieldcraft_elasticity --parallel 2
```

The build took 16.8 s. The no-solve test command
`python3 tools/gismo/test_fieldcraft_validate.py
/tmp/sct-gismo-final-build/fieldcraft_elasticity
/tmp/sct-gismo-h0-bundle-root-q16 /tmp/sct-gismo-h0-bundle-root-q32`
passed in 0.30 s. It checked the readbacks, output immutability, malformed or
repeated CLI options, and that the pilot path refuses before bundle loading
while authorization is absent. No FieldCraft assembly or solve was attempted.
