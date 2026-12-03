# Kernel design B-rep and SolidCraft record transport

**Status:** legacy V-rep host-transport contract and probe record. It is not the
canonical geometry contract for `native_nurbs_body_v1`, and the SolidCraft
plugin has not completed migration to that format.
**Plan:** [design-B-rep campaign addendum](../cad/design-brep-solidcraft-addendum.md)
**Parent capability:** [native edge treatments](edge-treatments.md)
**Project status:** [STATUS](../STATUS.md)

## Scope and goal

For legacy audited block-complex bodies, present design-level faces, edges and
vertices to SolidCraft without exposing internal block seams as ordinary
design entities. For the canonical NURBS-parent route, the persistent NURBS
body and its semantic boundary regions are the source of truth; temporary
Bezier extraction cells are never design entities. STEP and SolidCraft
`ImportRecords` are interchange views, not canonical volume geometry.

This document records the legacy design-B-rep and host-probe requirements.
The kernel's persistent-parent implementation does not complete plugin
selection, sidecar persistence, undo/redo or display migration.

A passing host probe proves only the observed API behavior and tested input
class. It does not qualify a production design exporter or a kernel-to-host
identity map.

## Identity and lineage

Every eligible exterior V-rep patch has exactly one lineage key:

`(operation_id, role, sketch_entity_id)`

`operation_id` is the stable generating operation identity; `role` is from a
coordinator-owned closed vocabulary; `sketch_entity_id` identifies the source
sketch entity and is absent only for roles that do not require one. Builders
assign lineage while constructing patches. It is never reconstructed from
coordinates, coplanarity, block IDs, coarse feature labels, record order or
host display names.

A design face is a maximal connected set of patches with the same lineage and
one exact carrier and parameter map. Distinct sketch entities remain distinct
faces even when tangent or coplanar. A patch spanning multiple sketch entities
must be split into exact non-overlapping parameter subdomains; otherwise
export refuses with `LineageSplitUnavailable`.

Design edges are maximal chains between the same pair of design faces, split
only at design vertices and carrying explicit edge provenance. Edges created
by interactions between operations must identify their parent design faces
and the exact intersection event/curve. If an exact curve or parameter map is
unavailable, export refuses with a typed reason; it must not invent a sketch
identity or fit a curve from samples.

## Design B-rep and maps

The design B-rep is a separate view of the same material boundary. Its faces
are carried by operation-defined planes, cylinders, ruled/extruded surfaces,
exactly assembled rational B-spline surfaces, or certified treatment
surfaces. Every accepted patch is proven to lie on its carrier. Trim loops
must be closed, oriented and exact; p-curves are emitted only when their
parameter maps are known and proven.

`DesignTopologyMap` is bidirectional:

- design face to owned `(block, side, subdomain)` patches;
- design edge to its ordered V-rep edge chain and incident blocks;
- design vertex to its V-rep vertex;
- every V-rep patch to exactly one design face.

The partition-shell `export_step` remains unchanged. Add separate design
exports for STEP and SolidCraft records. Legacy models without lineage remain
valid V-reps but are refused for design export with `LineageUnavailable`.

## SolidCraft transport and sidecar

Use only the exact `ImportRecords` constructs qualified by the host-version
vocabulary probe. The sidecar schema is `sct-design-map/v1`; it records host
document/feature identity, host version and revision, the hash of the record
set read back from SolidCraft, the native operand key/hash, canonicalization
rules, and semantic maps for faces, edges and vertices.

A host handle such as `F1:face:5` is a temporary selection handle, not semantic
identity. A record index is valid only against the exact record hash it was
mapped from. Geometry may verify a resolved identity within `HOST_MATCH`; it
must not create identity. On mismatch or missing operand, regenerate only
from the native model. A missing native operand prevents plugin geometry edits.

Records and sidecar state are applied atomically and restored together by
undo/redo and save/reopen. A hash mismatch, unsupported host version or failed
resolution leaves the previous timeline and sidecar byte-identical.

## Host references

No sketch, edge treatment or saved selection may silently rebind after a
native edit. The host-reference policy is pending owner confirmation: identify
affected references before applying an edit, allow cancellation, or apply with
those references visibly invalid in the host timeline. Until a persistence
mechanism passes all required topology-change cases, generated host names are
not accepted as semantic identity.

## Regularity

Design export and CAD display use the campaign's geometric-validity contract.
Boundary singularities, including collapsed control rows, rails, edges,
vertices and complete parameter faces, are allowed by D4 when the represented
physical solid passes its geometric validity checks. Singularities are not
limited to contact rails, and a strict positive-Jacobian certificate over the
closed parameter domain is not required for design export. The exporter must
record the singular locus and still establish exact/certified geometry,
conforming traces, shell closure, no folds or overlaps, material coverage and
lineage.

Analysis admissibility is deferred and separate from geometric export. Do not
gate design B-rep construction or SolidCraft transport on field spaces,
singular quadrature or regular-map reconstruction. The record does not claim
that every boundary-singular map is suitable for IGA.

## Refusals

At minimum, export returns typed refusals for `LineageUnavailable`,
`LineageSplitUnavailable`, `CarrierUnavailable`, `EdgeCurveUnavailable`,
`PcurveUnavailable`, `HostVersionUnsupported`, `RecordHashMismatch` and
`TopologyReferenceAffected`. The coordinator owns extensions to this list.
Every refusal preserves the prior model, host timeline and sidecar bytes.

## Qualification

See the active plan for exact host probes, independent topology/geometry
oracles, invariance copies, corpus coverage, gates and thresholds. No
production capability is claimed from synthetic cube probes alone.
