# `treat_edges` volumetric backend bridge remains unqualified

## Reproduction

From the repository root, run:

```sh
cargo test --test edge_request_preflight
```

The generated prism requests pass native-model audit, lineage classification,
and exact semantic selection-to-block-edge-span resolution. The public result
is still an atomic `SectionPlannerRefused`; the input JSON is returned
unchanged. This is intentional: no complete local volume edit is currently
connected to the frozen API.

## Available native primitives examined

- `local_edge_span_profile::construct_local_edge_profile` creates exact 2D
  profiles. Circular fillets now support convex angles with rational unit rail
  directions; chamfers remain straight setback segments. The function returns
  profile controls and contact rails, not modified 3D block nets.
- `local_edge_span_propagation::propagate_exact_cuts` closes requested tensor
  subdivisions over conforming block faces and checks exact restricted traces.
  It proves subdivision conformity, not treatment geometry, shell closure or
  material coverage.
- `edge_ops::local_edge_span::selection::resolve_design_chain_spans` resolves
  semantic face lineage to exact shell coedges and block-edge spans. The
  `treat_edges` preflight now calls this resolver after classification.
- `edge_treatment_complex::treat_through_edge` creates native blocks for a
  narrow affine-column construction. Its admission requires `affine_bounds`,
  a constant section through the selected column, an external Cartesian rail,
  and equal setbacks for chamfers. Its output is a `TreatedColumn` of spans;
  it does not carry a complete updated `design_faces` lineage map or a
  whole-model coverage/regularity report required by `EdgeTreatmentOutcome`.
- `edge_treatment_complex::treat_complex_cell_edge` replaces one affine cell
  and checks strict positive closed-cube certificates plus incidence. That
  certificate is a narrower sufficient check than current D4 requires and
  does not by itself establish whole-solid injectivity or coverage. Its output
  likewise does not provide semantic lineage for the new treatment face.

Calling either constructor from `treat_edges` and wrapping its blocks as an
accepted model would therefore fabricate missing semantic ownership and
claim audits that the primitive did not perform. Neither primitive is used as
a hidden fallback.

## Missing implementation

The public operation needs a constructor that consumes the resolved spans,
constructs and shares the modified 3D traces, transfers untouched design-face
lineage, assigns treatment-face lineage, and returns a complete candidate
model. The candidate then needs an exact closed-shell and interface audit, a
geometric validity/material-coverage check, and a construction-specific proof
of no fold, reversal, self-intersection or volumetric overlap. D4 permits
declared boundary singularities beyond contact rails; a strict closed-domain
Jacobian certificate is not mandatory. The current profile and propagation
modules do not provide these steps as one operation.

## Current scope

`treat_edges` performs native audit, semantic class/size preflight and exact
selection resolution. A valid selection is refused with
`SectionPlannerRefused` until the constructor and its whole-model evidence
exist. Invalid lineage, host identity, edge class, junction or incidence keeps
its corresponding typed refusal. Every refusal returns the exact original
operand. No plugin or host-only operation is invoked.
