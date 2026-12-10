# Decision: optional native NURBS export to G+Smo

Kind: Owner-approved capability format decision.
Status: approved by the owner through the S5.1 specification supplied on
2026-12-10.
Date: 2026-12-10.

## Decision

Add an optional export adapter from the authoritative
`native_nurbs_body_v1` representation to G+Smo `TensorNurbs3` XML. Emit
separate `gismo_geometry_map_v1`, `gismo_boundary_map_v1` and
`gismo_export_audit_v1` JSON artifacts to preserve native parent identities,
patch ordering, interface orientation, semantic boundary regions and the
conversion audit.

The exact native body remains authoritative. Export is derived and must not
modify persistent controls, knots, interfaces, design identities or history.
The Rust kernel and SolidCraft plugin gain no required G+Smo or C++
dependency; the XML reader and analysis tools remain optional external
utilities.

## Admitted scope

- Structurally valid native NURBS bodies with positive weights and unique
  persistent parent IDs.
- Interfaces that cover one complete side of each incident parent and whose
  exact traces agree.
- Rational data converted to the target's binary64 representation with the
  projection and common-weight gauge documented in the capability contract.
- Explicit refusal for invalid parents, inconsistent traces, incomplete
  boundary coverage, duplicate identities and partial-side interfaces.

The exported scalar values are not claimed to be an exact rational
representation or to have a certified physical deviation bound. The exact
input body is preserved as the source artifact.

## Separation from mechanical qualification

Successful XML export or import does not establish CAD validity, global
material coverage, analysis-space compatibility, quadrature accuracy or
solver agreement. These are separate qualifications. The mapped C0
preflight utility remains limited to its documented witness; comparative
elasticity claims are tracked separately under `docs/results/`.

## Revisions

Changing a versioned map schema, its identity/order semantics or the
authoritative-source rule requires a new owner decision. Extending G+Smo
mechanical coupling to partial interfaces also requires its own capability
contract and qualification.
