# Native parent representation export to G+Smo

Kind: Capability.
Status: implementation candidate on `capability/s51-gismo-xml-export`; the
geometry-map, boundary-map and audit schemas await owner approval. This is a
representation-transfer adapter. It does not qualify a body for CAD validity
or analysis.

## Inputs and admitted class

The input is one structurally valid `native_nurbs_body_v1` `NurbsBody` with
positive rational weights, unique persistent parent IDs and exact interface
trace comparisons. Every declared interface must cover one complete side of
each incident parent. Each complete parent is emitted as one independent
G+Smo tensor NURBS geometry, and the separate boundary map allows a reader to
connect exact whole-side interfaces as a `gsMultiPatch`.

The exporter preserves each parent ID in the exact native-body artifact and
in `gismo_geometry_map_v1`. Numeric G+Smo geometry IDs are zero-based,
contiguous ordinals assigned by sorting persistent parent IDs. The sorted
`parents[]` array in the native-body artifact uses the same order. No
project-specific attribute is added to a G+Smo XML element.

## Representation and conversion

The XML contains `Geometry type="TensorNurbs3"`, a
`TensorNurbsBasis3` over a `TensorBSplineBasis3`, three `BSplineBasis`
components indexed `0`, `1`, and `2`, and `coefs geoDim="3"`. Parameter axes
0, 1, and 2 are named `u`, `v`, and `w` respectively. The native control
lattice is w-fast; G+Smo control rows are emitted u-fast. Exact rational knot
values and projected control coordinates are converted to binary64 and
written with 17 digits after the decimal point. Weights are divided by the
largest positive stored weight within each parent, a common projective gauge
change that leaves the represented rational map unchanged in exact
arithmetic.

The five outputs are kept distinct:

1. Standard G+Smo geometry XML.
2. The exact existing `native_nurbs_body_v1` source and topology.
3. `gismo_geometry_map_v1`: geometry IDs, native IDs, axes, degrees, knot
   vectors, active domains, lattice dimensions and control-order conventions.
4. `gismo_boundary_map_v1`: exact interface sides and orientation, external
   sides, and semantic boundary regions.
5. `gismo_export_audit_v1`: structural counts, scalar-conversion policy and
   explicit qualification statuses.

No maximum physical deviation is claimed for binary64 conversion. The exact
native-body artifact remains authoritative.

## Refusals

- Invalid parents, incomplete side coverage, duplicate IDs, or mismatched
  interface traces.
- An interface over only part of a parent side. The current G+Smo
  `gsMultiPatch` reader adapter supports full-side connections; it does not
  split or refine native parents to make a partial connection fit.
- Parent counts that cannot be assigned unique G+Smo integer geometry IDs.
- The `conforming-analysis` mode. Geometry export does not define a conforming
  field, interface constraints, quadrature or a mechanics package.

Refusals write no output artifacts. The CLI reports a typed `refused` status
and exits unsuccessfully.

## Tolerance and regularity

No geometric tolerance is introduced. Scalar conversion uses the target's
binary64 representation; its output is not presented as an exact geometry or
an approximation with a certified physical deviation. The exporter checks
native structural consistency and exact interface traces. It does not check
global injectivity, material coverage, shell validity, geometry-to-host
agreement, finite-element stability, integration accuracy or analysis
admissibility. Those remain separate contracts.

## Acceptance tests

- The asymmetric witness has distinct degrees, knot-vector lengths, lattice
  dimensions and active intervals on the three axes, plus nonuniform positive
  weights. Tests compare every exported control and weight in G+Smo's axis
  order.
- Fifty seeded parents pass export and exact native-sidecar roundtrip. Each is
  also translated, cyclically axis-permuted and uniformly scaled before
  export.
- Invalid weights and control-lattice dimensions refuse without mutating the
  input. A partial interface refuses.
- An independent G+Smo reader checks XML loading, parent-to-geometry ordering,
  `gsMultiPatch` interfaces, and position/derivative values against an
  independently generated exact-rational witness. This reader check is
  tracked separately until the pinned G+Smo build is available.
