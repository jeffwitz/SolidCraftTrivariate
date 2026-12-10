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
`main` at `8f9639ebc8ab888918dc3722b052476c25911287`. The public Rust exporter
and C++ driver remain optional development tools; no dependency was added to
the Rust kernel or WASM plugin. The `native-parents` exporter has a 50-case
seeded Rust test and an asymmetric rational witness read by the pinned G+Smo
parser. It exports the persistent parents and their exact whole-side
interfaces. The public CLI still refuses `conforming-analysis`.

The FieldCraft `x64_y64` h0 comparison passed at q16 and q32 (104/104 frozen
gates). The same geometry then passed the frozen q16 Rust/G+Smo comparison at
h1 and h2 (20/20 gates at each level). These are solver-agreement results for
the exact Q2 C0 spaces and boundary selections in the linked protocols; they
do not establish q16 convergence at h1/h2 or continuum convergence. The
analysis spaces have respectively 171, 975 and 6,399 scalar DOFs at h0, h1
and h2. See
[`rust-gismo-fieldcraft-h0-r2-comparison-final.md`](../results/rust-gismo-fieldcraft-h0-r2-comparison-final.md)
and the [h1/h2 report](../results/rust-gismo-fieldcraft-h1-h2/README.md).

A temporary `conforming_view()` serialization prototype exists for a
two-parent partial interface. It preserves source parents and explicit
incidence/provenance and refuses unequal tangent degrees. Explicit G+Smo C0
preflights passed for the identity orientation and one swap-plus-reversal
orientation (`swap=true`, `flip_second=true`). Other orientation combinations
remain unverified. These are geometry/topology preflights, not qualification
of a general analysis basis or partial-interface mechanical coupling.

G+Smo and gsElasticity are pinned optional external components. Their source
or linked binary must not be redistributed pending clarification of license
coverage. Do not describe this candidate branch as generally integrated in
`main`; broader geometries, h3, partial-interface mechanics, higher
continuity and general analysis admissibility remain open.
