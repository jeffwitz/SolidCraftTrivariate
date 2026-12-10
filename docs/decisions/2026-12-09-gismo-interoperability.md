# Decision: optional G+Smo interoperability boundary

**Status:** Approved by the owner on 2026-12-09 in the S5.1 work request.

## Context

SolidCraft Trivariate owns design geometry and its persistent NURBS parents.
The project will compare its Rust elasticity implementation with the external
G+Smo/gsElasticity engine, initially on C0 multipatch spaces. G+Smo must not
become a required dependency of geometry construction, the Rust library, or
the SolidCraft WASM plugin.

## Decision

1. The transfer reads audited SolidCraft NURBS bodies and produces a derived
   G+Smo-native geometry XML file. It never mutates the source body or its
   history.
2. `native-parents` transfers persistent parents directly when their
   certified interfaces are representable. `conforming-analysis` may create
   a temporary exact restriction/refinement view for C0 analysis where the
   direct multipatch topology cannot express partial interfaces or T-junctions.
   This view is not stored as design geometry.
3. Generated mapping and audit sidecars describe parent/interface provenance
   and floating-point conversion. They are analysis artifacts, not SolidCraft
   document state or a new native-history/sidecar schema. Any persistent
   storage or host-document format change requires a separate owner decision.
   For this requested export, the derived filenames are `geometry.xml`,
   `geometry-map.json`, `boundary-map.json`, and `export-audit.json`, with
   generated artifact discriminants `gismo_geometry_map_v1`,
   `gismo_boundary_map_v1`, and `gismo_export_audit_v1`. The XML remains in
   G+Smo's standard format. These artifact names and versions are covered by
   the owner's explicit S5.1 request; they do not become persisted design
   formats.
4. The first comparison uses C0 displacement continuity only. Mortar/Nitsche
   coupling and higher-continuity transfer are outside this milestone.
5. G+Smo and gsElasticity are optional external dependencies with exact
   revisions recorded by the reproduction tooling. Their source is not
   vendored. License coverage is checked before any redistribution.
6. Geometry-transfer qualification is separate from the quantitative
   Rust/G+Smo elasticity claim. Freeze the claim protocol and corpus before
   running comparative measurements.

## Consequences

- Rust and G+Smo independently construct their analysis spaces, assemble
  systems and solve them from common geometry, loads, material properties and
  a demonstrated common approximation space.
- The XML reader in the pinned G+Smo build is an independent interoperability
  oracle; parsing the generated XML with a local serializer is insufficient.
- Exact rational source geometry and its floating-point analysis export are
  reported separately, including transfer error bounds.
- Structural boundary validation, global geometric validity and analysis
  admissibility remain separate statuses; the exporter does not invent a
  global injectivity certificate.
- Unsupported interfaces, ambiguous orientation or invalid conversion cause
  explicit refusal rather than geometric repair.
