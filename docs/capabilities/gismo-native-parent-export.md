# Native parent representation export to G+Smo

Kind: Capability.
Status: implementation candidate on `capability/s51-gismo-xml-export`, a
subset of the owner-approved S5.1 interoperability boundary. This is a
representation-transfer adapter. It does not qualify a body for CAD validity
or analysis.

## Inputs and admitted class

The input is one structurally valid `native_nurbs_body_v1` `NurbsBody` with
positive rational weights, unique persistent parent IDs and exact interface
trace comparisons. Every declared interface must cover one complete side of
each incident parent. Each complete parent is emitted as one independent
G+Smo tensor NURBS geometry, and the separate boundary map allows a reader to
connect exact whole-side interfaces as a `gsMultiPatch`.

The input native body remains the exact source. `gismo_geometry_map_v1`
preserves each parent ID and its zero-based XML geometry ordinal. Ordinals are
assigned by sorting persistent parent IDs. The boundary map uses the same
ordinals as G+Smo patch indices. No project-specific attribute is added to a
G+Smo XML element.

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

The four derived outputs are kept distinct:

1. `geometry.xml`: standard G+Smo geometry XML.
2. `geometry-map.json` (`gismo_geometry_map_v1`): XML geometry ordinals, native
   IDs, axes, degrees, knot vectors, active domains, lattice dimensions and
   control-order conventions.
3. `boundary-map.json` (`gismo_boundary_map_v1`): exact interface sides and
   orientation, external sides, and semantic boundary regions.
4. `export-audit.json` (`gismo_export_audit_v1`): structural counts,
   scalar-conversion policy and explicit qualification statuses.

No maximum physical deviation is claimed for binary64 conversion. The exact
input native body remains authoritative.

## Refusals

- Invalid parents, incomplete side coverage, duplicate IDs, or mismatched
  interface traces.
- An interface over only part of a parent side. The current G+Smo
  `gsMultiPatch` reader adapter supports full-side connections; it does not
  split or refine native parents to make a partial connection fit.
- Parent counts that cannot be assigned unique G+Smo integer geometry IDs.
- The `conforming-analysis` mode while its temporary restriction/refinement
  view, interface constraints, quadrature and field qualification remain
  open. It currently returns a typed refusal and writes no files.

A geometry-only conforming-view prototype also exists in the candidate branch.
It serializes exact temporary Bezier restrictions with source-parent/domain
provenance and explicit whole-cell interface maps. The pinned G+Smo reader
loaded the three cells of the existing two-parent partial-interface witness;
its explicit boundary-map preflight applied both interfaces, and one rational
position/derivative sample matched the independent affine oracle. This is a
named geometry-transfer preflight only. It does not enable the CLI mode or
qualify a `gsMultiBasis`, global DOF ordering, or analysis space. See the
[conforming-view preflight report](../reviews/2026-12-09-gismo-conforming-view-preflight/README.md).
A second partial-interface witness with a tangent-axis swap and reversal also
passed the pinned reader and explicit-interface preflight; this extends the
named geometry check to that orientation only. See the
[orientation preflight report](../reviews/2026-12-09-gismo-conforming-orientation/README.md).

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
- Fifty seeded parents pass export and exact `native_nurbs_body_v1` JSON
  roundtrip. Each is also translated, cyclically axis-permuted and uniformly
  scaled before export.
- Invalid weights and control-lattice dimensions refuse without mutating the
  input. A partial interface refuses.
- The pinned G+Smo v26.09.0 reader loaded the asymmetric XML as two
  `TensorNurbs3` patches with degrees `[1,2,3]`, shape `[3,4,5]`, and the
  expected knot vectors and domains. Its four sample positions and derivative
  matrices differ from the independent Fraction oracle by at most
  `2.842e-14` and `7.105e-14`, respectively (acceptance threshold `1e-10`).
  The map ordinal order is 0=`alpha-parent`, 1=`zeta-parent`.
- The independent `gismo_boundary_map_v1` checker built one explicit
  `gsMultiPatch` interface from ordinal 1, axis 2 upper to ordinal 0, axis 2
  lower, with no tangent swap or flips; it did not call `computeTopology`.
  The C0 topology preflight found 396 free vector degrees of freedom versus
  432 when unconnected, verified 90 paired trace entries shared global
  indices, and passed an affine patch test using Gauss-Legendre order 16 with
  trace jump `2.22045e-16` and residual `7.73962e-11`. These are integration
  preflight diagnostics, not a comparative elasticity measurement.
- In this pinned reader, `Geometry.id()` reports 0 for both objects even
  though their XML `id` attributes are 0 and 1. Native identity therefore
  comes from the XML order and the explicit sidecar ordinal mapping, not that
  runtime property.

Reproduce the external checks after building the optional pinned reader:

```sh
tools/gismo/build_pinned.sh /tmp/gismo-s51-pinned
/usr/bin/time -p python3 tools/gismo/check_asymmetric_witness.py \
  --reader /tmp/gismo-s51-pinned/reader-build/gismo_xml_audit \
  --preflight /tmp/gismo-s51-pinned/reader-build/gismo_elasticity_preflight \
  tests/references/gismo/geometry.xml \
  tests/references/gismo/geometry-map.json \
  tests/references/gismo/boundary-map.json \
  tests/references/gismo/asymmetric_exact_values.json
```
