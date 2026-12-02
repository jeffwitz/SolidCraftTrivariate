# Decision: canonical NURBS bodies and prepared-edge histories

Kind: Capability format decision.
Status: owner-approved format, implemented for the admitted parent-preserving
edge class and integrated into `main` from `codex/nurbs-curved-edge-treatments`
at `5d088b4` on 2026-12-02. Full builder and plugin migration remain open.
Date: 2026-12-01.

## Authoritative geometry

`native_nurbs_body_v1` stores `parents`, `interfaces`, `boundary_regions` and
`embedded_edges`. Each parent has a persistent `id`, three `degrees`, three
exact rational `knots` arrays, a three-dimensional `shape`, and homogeneous
`controls` in w-fast order. Knots are `[numerator, denominator]` with a positive
denominator. Controls remain primitive common-gauge `[wx, wy, wz, w]` integers
with positive weights. Arithmetic uses arbitrary-precision rationals before
the existing i64 control and i128 parameter storage checks.

No extracted Bezier-cell array is stored as the current geometry. Extraction,
spatial certification and a bounded conforming STEP compatibility view are
derived operations. They may introduce temporary coordinates in neighbors;
they do not edit the serialized parents. The compatibility view has its own
budget and may refuse without invalidating a structurally valid native body.

## Incidence and source identity

A boundary region names a parent, normal parameter axis, upper/lower side,
and two increasing rational intervals in ascending tangent-axis order. An
interface pairs two such regions and the existing swap/flip orientation.
The two sides need not have identical internal knots or degrees. Their maps
are compared exactly after temporary common refinement. Each parent side
must be covered exactly once by interface or semantic-boundary rectangles.

Semantic boundary regions retain `feature`, `lineage` and an object containing
other source metadata. Legacy block/side assignments are replaced by native
parent regions. Source curve intervals require exact parameter transport;
ambiguous transport is an explicit refusal. Legacy local axial frames are
normalized to world coordinates on import.

An embedded edge retains its original pair of design-face names and piece
index. Its fold segments identify a parent, the interior crease parameter,
the exterior side, the axial direction and the source block identities. The
crease identity survives a chamfer or fillet that removes its physical sharp
line. A structural parse alone is not proof that arbitrary edge metadata
describes the intended geometric feature; edit admission revalidates the
prepared source and its operation history.

## Preparation and history

`embedded_nurbs_operand_v1` is the operation envelope for this
capability. It retains the immutable legacy source used for migration, the
dimensionless preparation policy, the native operation records and one current
`native_nurbs_body_v1` body. The source snapshot is replay input, not a second
authoritative current geometry. It is not replaced with the growing extracted
views of later edits.

Preparation is an explicit topology change. Its finite T1/T2/fan templates
record why a source corner needs a folded parent; inherited compatible pairs
are fused directly. Treatment then changes knots, degree and controls inside
the prepared parents. It cannot change their IDs or count. Replacing a
previous treatment uses the prepared source of that edge and preserves the
other edited parents. Both profiles retain the same degree-two contact basis;
fillet contact joins are effectively C1 by exact homogeneous derivative
identities even though that basis also admits the C0 joins of a chamfer.
The old crease is removed only when the complete parent admits exact knot
removal; arithmetic exhaustion is a refusal, not a reason to choose another
variant. Replay must reproduce the complete current body,
including topology and lineage, exactly before a stored operand is admitted.

The initial source is an already valid material complex. Template certificates
prove preservation of its material by local oriented boundary degree, positive
bilinear determinants and exact coverage. These are separate from the final
per-span local Jacobian certificates. Neither the structural JSON validator
nor local Jacobian positivity is advertised as a universal validity proof for
an arbitrary untrusted source complex.

## Migration boundaries

Legacy readers and their already qualified operations remain available for
existing files. This capability adds the native body path; it does not extend
the frozen persistent-Bezier subdivision strategy. A construction or export
outside the qualified geometric or storage domain refuses explicitly. No
fallback silently serializes extracted cells as new native parents.

Top/bottom edges, arbitrary curved edge chains, three-edge vertex blends and
the SolidCraft selection UI need their own preparation and integration gates.
The planar extrusion gate does not qualify those operations by analogy.
