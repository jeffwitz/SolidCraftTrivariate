# Decision: preserve logical NURBS volumes through knot refinement

Kind: Capability.
Status: owner-directed architecture policy, implemented for the admitted
straight extrusion-edge class and integrated into `main` from
`codex/nurbs-curved-edge-treatments` at `5d088b4` on 2026-12-02. General
curved-edge and host migration remain open. See the
[integration report](../cad/embedded-edge-operations/validation.md).
Date: 2026-12-01.
Inspected source baseline: `300e68466ef76283363688890370446d31a38464`.

Amended for migrated constructors by [U0](2026-12-20-single-compiled-volume.md).
The complete design may determine the parent layout; extraction still does
not create new persistent volumes.

## Owner direction

The owner requires a native trivariate kernel. A substantial part of the
existing strategy for placing knots and contact lines should be retained.
Refinement must no longer split logical solids or volumes unless there is a
strong, explicit geometric or topological reason.

This decision records that direction. It does not declare a new JSON format
implemented, choose a floating-point replacement for exact storage, or qualify
a general fillet constructor.

## Problem identified in the baseline legacy path

`BracketBlock` stores an identifier, three degrees and homogeneous controls.
It is a rational tensor Bezier cell without internal knot vectors. The generic
`treat_edges` path builds and propagates partitions of these cells, then
persists the resulting children as blocks. Its whole-face incidence contract
therefore turns a representation refinement into a persistent partition change.

The repository already has substantial NURBS support:

- `nurbs_tensor_assembly::C0Tensor` and `assemble_cover` assemble compatible
  cells into tensor patches with knots and boundary/interface subdomains.
- `nurbs_knot_reduction` removes degree-one knots only after exact reinsertion
  checks.
- `spline_support::TensorSupport` carries degrees, knots, control shape,
  homogeneous controls and exact restrictions of its source spans.
- `edge_treatment_complex::ColumnNurbs` and `build_selected_nurbs` retain
  parent identities for a restricted parametric treatment path.
- `exact::nurbs` supplies exact curve knot insertion/extraction, and the
  certificate, provenance, replay and independent-oracle layers are reusable.

These are not yet one authoritative editable volume representation shared by
the generic operation, incidence, persistence and export paths. The gap is
integration of that representation, not absence of all NURBS algorithms.

## Normative distinction

1. **Logical trivariate volume:** a persistent NURBS chart with a stable
   identity, degrees, three knot vectors, a control lattice and provenance.
2. **Knot span:** a parameter interval or tensor cell inside that same volume.
   Insertion, multiplicity change and degree elevation may change the span or
   control count without creating a logical volume.
3. **Extracted Bezier cell:** a derived view for exact predicates, integration,
   certificates and bounded interchange adapters. Its identifier belongs to
   the parent/domain view; it is not a new persistent model volume.
4. **Design boundary region:** a semantically identified portion of a parent
   boundary. One NURBS face may carry several such regions after a treatment;
   their creation does not require splitting the parent volume.

Bezier extraction is permitted and expected. Persisting its cells as the new
canonical model is not an acceptable implementation of knot refinement.

## Refinement and interfaces

- Reuse physical contact computation, parameter inversion, source interval
  tracking, axis orientation and knot placement where their predicates hold.
- Insert a knot in the affected NURBS parent and update its controls exactly.
  Preserve the parent identity and the represented map.
- A geometric interface may join faces with different knot partitions.
  Compare the traces in a common, temporary refinement after accounting for
  orientation, degree, parameter domains and homogeneous gauges.
- Do not mutate a neighbor merely to make its stored knot partition agree.
  Geometry-preserving insertion on one side must leave that neighbor intact.
- If a later control edit actually moves the common boundary, shared geometry
  must be updated coherently or the operation must be refused. Knots do not
  remove this physical compatibility requirement.
- An internal tensor knot still spans that parent's transverse parameter
  directions. This policy does not claim THB/T-spline local refinement.

## Persistent partition changes require evidence

For dimensional edits apply [U0-E](2026-12-21-deform-before-repartition.md)
first, including to a change in fine connectivity within unsplit parents.

A split is a separate explicit operation, with its source parent, resulting
parents, changed domains and geometric/topological reason recorded. Examples
of admissible reasons include disconnected material or a demonstrated need
for multiple tensor charts under the operation's declared construction class.
Declared parameter-boundary singularities remain available under D4 and must
be considered before concluding that a split is necessary.

An implementation limitation, inability to compare different knot vectors,
exporter preference, quadrature convenience, IGA preparation or a certificate
subdivision is not by itself a reason to create persistent volumes. If the
single-parent construction is unproved and there is no qualified justified
split, return an explicit refusal. Do not silently restore global cut closure.

Splitting a design B-rep face into semantic regions, or introducing a new
treatment face, is distinct from splitting a volumetric parent.

## Acceptance observables

Report these independently:

- logical volume identities and count;
- knot vectors, multiplicities and nonzero span counts;
- control-point count;
- temporary extracted cell count;
- explicit partition-change events and their reasons.

For geometry-preserving knot insertion, logical volume count and identities,
physical boundary, semantic lineage and material volume are invariant. For a
qualified treatment inside existing parents, the same parent-invariance rule
applies; physical boundary and material volume change as specified by the edit.

The first migration gate is a pair of parents sharing a face: insert a knot
in one parent only, preserve the other byte-for-byte, and prove exact interface
identity through a temporary common refinement. A later straight-edge witness
must preserve its logical volume identity through two sequential treatments.

## Consequences for current work

The curved-collar branch remains an experimental geometric construction and
oracle checkpoint; growing its persistent Bezier complex is not the target
architecture. The later straight-edge implementation qualifies persistent
parents for its stated class, not arbitrary curves or all body families. The
`i64` storage limit remains a separate numerical issue: adding knots neither
solves that limit nor requires switching to floats.

See [the migration contract](../capabilities/native-nurbs-volumes.md).
