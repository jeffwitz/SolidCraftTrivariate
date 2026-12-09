# G+Smo elasticity interoperability

## Purpose

Transfer audited persistent SolidCraft NURBS volumes to the optional
G+Smo/gsElasticity analysis stack, and compare independent 3D linear
elasticity solves on the same geometry and rational approximation space.
SolidCraft remains the source of design geometry. G+Smo is an optional
external analysis engine; it is not linked into the Rust kernel or the
SolidCraft WASM plugin.

## Admitted class

The initial geometry class is a `NurbsBody` whose positive-weight rational
tensor-product parents and certified C0 interfaces can be represented by the
selected export mode. The primary analysis witness is the repository's
FieldCraft bracket geometry, whose source recipe/model audit is retained.
`NurbsBody::validate_structure` checks parent data, exact interfaces and full
side coverage; it does not prove global injectivity or material coverage.
The exporter must report those proof states separately and cannot promote
structural validity into a geometry-valid claim. Transfers are explicit
floating-point analysis views of the exact rational source; the source body
must remain byte-identical.

Two modes are intended:

- `native-parents`: export the persistent parent patches and their exact
  interface lineage where the G+Smo topology can express it directly.
- `conforming-analysis`: export a temporary, exactly restricted/refined
  analysis view when partial interfaces or T-junctions require a common C0
  patch partition. This view must not replace or mutate persistent parents.

The mode may not silently change the geometry or the analysis space. Any
unsupported interface, invalid parent, unrepresentable finite value, or
unresolved orientation must result in a typed refusal.

## Required transfer data

For each patch, export degree, knot vectors, control-net dimensions, physical
control coordinates, rational weights, parameter-domain mapping and stable
parent identity. Export certified interface identities, face pairing,
tangential-axis permutation and reversals. Keep mappings and audit data beside
the G+Smo XML. The floating-point conversion and its error bound must be
reported separately from exact source geometry.

## Qualification requirements

- Asymmetric tensor-product fixtures detect axis-order and control-net
  transposition errors.
- Geometry, first derivatives, Jacobian orientation, interfaces, volume and
  selected boundary measures are checked against independent Rust
  evaluations.
- Tests include rigid motions, axis permutations and uniform rescaling, plus
  near-miss invalid interfaces and atomic refusals.
- Mechanical comparison is a separate quantitative claim. Its protocol,
  corpus, held-out cases, solver versions, rational spaces, constraints,
  loads, quadrature, observables and thresholds must be frozen before
  measurement.
- C0 continuity is the only interpatch continuity admitted in this milestone.
  Partial interfaces and T-junctions require an exact conforming analysis view
  or a refusal; mortar/Nitsche methods and higher continuity are out of scope.

## Current status

Candidate work is on `luna/gismo-elasticity-interoperability`, based on
`main` at `8f9639ebc8ab888918dc3722b052476c25911287`. The `native-parents`
export has a 50-case seeded Rust test and an asymmetric rational witness read
by the pinned G+Smo parser. A temporary `conforming_view()` serialization
prototype also exists for a two-parent partial interface: it preserves source
parents and explicit incidence/provenance, and refuses unequal tangent
degrees. Its Rust tests pass, and the pinned G+Smo reader and explicit C0
preflight load the three temporary cells, apply both mapped interfaces, and
report zero trace jump for the identity-orientation witness. A second named
partial-interface witness now passes with `swap=true` and
`flip_second=true`; other orientation combinations remain unverified. These
checks cover only their explicit maps, not a qualified general analysis basis,
injectivity, material coverage, or analysis-admissibility result. The public
CLI continues to refuse `conforming-analysis`.

Pinned G+Smo/gsElasticity and the native exporter pass an asymmetric geometry
transfer check and a synthetic affine C0 preflight. The actual `gsDofMapper`
permutation has been audited against the Rust canonical maps for all 15 frozen
FieldCraft h0-h2 manifests, including every oriented C0 face pair. The
FieldCraft geometry inputs and independent oracle pass their frozen
structural checks. Exact support/load face-set mapping and q16 area,
resultant, and moment checks now pass for all 15 manifests. The cross-solver
FieldCraft claim remains gated on a complete runtime environment manifest,
then the G+Smo h0 mechanics executable pin and an explicit x64-y64 h0/q16
pilot sequence. The runtime manifest is now frozen, but those solver/pilot
artifacts are not yet available. The frozen raw-path gate now passes
(`fieldcraft_nurbs_h1`, 1/1); this is a Rust regression test, not a
Rust-versus-G+Smo observation. No FieldCraft cross-solver solve has run. The
software remains an external optional
development tool. Local pinned builds are used without redistribution;
gsElasticity source/binary redistribution is blocked pending clarification
of license coverage. Do not describe this capability as generally integrated
or mechanically validated.
