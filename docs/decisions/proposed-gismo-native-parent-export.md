# Proposal: G+Smo native-parent representation export

Status: proposed, not approved by the owner.

## Context

The native kernel stores exact rational tensor-product NURBS parents. An
optional geometry transfer to G+Smo should leave that authoritative body
unchanged and keep parent identity and interface provenance available to the
reader. G+Smo XML stores tensor NURBS maps with floating-point scalar values;
its `gsMultiPatch` topology connects complete parent sides.

## Proposed contract

- `export-gismo MODEL native-parents GEOMETRY.xml NATIVE_BODY.json
  GEOMETRY_MAP.json BOUNDARY_MAP.json EXPORT_AUDIT.json` writes five distinct
  artifacts without adding a G+Smo dependency to the Rust library or CLI.
- The geometry file contains only standard G+Smo `TensorNurbs3` objects. Each
  G+Smo integer geometry ID is a zero-based ordinal over parents sorted by
  persistent native ID; no custom XML attributes are used.
- The exact body remains in the existing `native_nurbs_body_v1` schema. The
  proposed `gismo_geometry_map_v1`, `gismo_boundary_map_v1` and
  `gismo_export_audit_v1` artifacts map IDs and parameter axes, preserve exact
  rational interface/boundary data, and state what the exporter checked.
- The XML transfer converts exact rational coordinates, knots and normalized
  weights to binary64 with 17 decimal digits. It claims no global physical
  deviation bound. The exact native JSON remains authoritative.
- Interfaces are consumable by `gsMultiPatch` only when each side covers the
  complete parent face. Partial interfaces are typed refusals; parent
  subdivision is outside this exporter.
- `conforming-analysis` remains a typed refusal until the analysis basis,
  trace constraints, quadrature and field qualification are separately
  specified and approved. No mechanics measurement is part of this proposal.

## Owner decisions requested

1. Approve or revise the three `gismo_*_v1` sidecar schemas and their output
   filenames.
2. Confirm that binary64 G+Smo XML plus an exact native-body artifact is the
   desired transfer contract, with no claimed maximum physical deviation.
3. Confirm that the first topology scope is whole-side interfaces only.
4. Confirm whether the CLI command and typed refusal for the reserved
   `conforming-analysis` mode should ship in this milestone.

This proposal does not claim any of these decisions has been made.
