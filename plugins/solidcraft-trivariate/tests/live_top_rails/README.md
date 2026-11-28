# Matched bracket live edge selections

`selection-27880.json` is a read-only `selection.get` capture from SolidCraft
0.48.1 instance 27880, open on `ribbon-bracket-matched.sc`. It contains ten
linear edge picks in the plane `z = 40 mm`: indices 33, 56, 17, 159, 170, 75,
144, 89, 111 and 127. Together they cover the two adjoining upper rails of
lengths 60 and 50 mm. The capture does not change the live document.

The grouped plugin requests are in the `tests/` directory:

- `ribbon-bracket-top-rails-live-fillet.json`
- `ribbon-bracket-top-rails-live-chamfer.json`

They use the ten captured indices and pick points. The sharp reference volume
is 32144.778925534698 mm³. At setback `r = 0.25 mm`, the analytic losses are
`110 I1 - I2`, where fillet has `I1 = r²(1 - π/4)`,
`I2 = r³(5/3 - π/2)`, and chamfer has `I1 = r²/2`, `I2 = r³/3`.
The expected result volumes are recorded in the fixture JSON. The independent
geometric tolerance is 0.00002 mm³.

The separate curved-edge cases are also in `tests/`:

- `ribbon-bracket-curved-edge-162-fillet.json`
- `ribbon-bracket-curved-edge-162-chamfer.json`
- `ribbon-bracket-curved-edge-167-fillet.json`
- `ribbon-bracket-curved-edge-167-chamfer.json`

Indices 162 and 167 are the upper and lower inner elbows from the prior host
census at `../fixtures/ribbon-matched-edges.json`; they are not part of the
current live selection. Their independent expected loss uses
`C = (60 - 14) + (50 - 14) + 3π` and `C I1 + (π/4) I2`. The baseline resolver
had eight curved-edge no-matches; the fixed mapping now resolves all 212 census
rows. All six positive ribbon cases pass on the installed SolidCraft 0.48.1
host. The seventh case picks seam 152 and checks that its rejection preserves
the original volume. The independent STEP oracle verifies 28 material probes
per exterior-rail operation and 46 per inner-return operation.

The raw selection can be reread through the existing desktop MCP client in
`scripts/solidcraft_desktop_smoke.py` using the `selection.get` command. Keep
that request read-only; run the grouped operation fixtures against a fresh
copy of the matched bracket through the host plugin test harness.

To inspect the existing resolver diagnostic:

```sh
rtk proxy cargo test --manifest-path plugins/solidcraft-trivariate/Cargo.toml \
  real_matched_bracket_edges_resolve_to_unique_design_chains -- --nocapture
```
