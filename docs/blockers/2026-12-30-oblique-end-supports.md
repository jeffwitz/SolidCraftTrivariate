# Successive finishes at an oblique plane

**Resolved for passive end planes, 30 December.** The third approach
projects the motion of the shared end vertices as well as trimming the
profile. See the [placement contract](../capabilities/edge-layers.md#finishes-ending-on-an-oblique-plane).
The attempts below describe the earlier failure. No approximate
normal is used to measure a distance on these terminal planes.

Capability. Stop before changing the default route. The operator must
preserve the plane of a prior chamfer and the selected rails of the new
operation. An extra rail on the bevel would change the design.

## Reproduction on 287170a39

Use the two kernel exports under tests/regressions/edge_layers named
join_fillet_then_1 and usinage_coins_R4_fond_R1. As a synthetic kernel
probe, change the first fillet to a chamfer, moving its radius string
to distance. Keep all second selections and set their radius to 1 mm,
then 0.25 mm. These derived histories are not new SolidCraft exports.
Construction::plan followed by place rejects the oblique support normal.

## Attempts

1. Keep the rational direction of the plane. Divide by the maximum
   absolute component, then by the upper end of a rational square root
   enclosure of the squared length. Require the final squared length
   in [(1 - COLUMN_RELATIVE / 4)^2, 1]. Divide plane projections by
   the actual squared norm. Use the sign of the oriented triple product
   for incidental nonorthogonal turns, refusing zero. The normal bound
   alone does not bound the finished surface. The two examples still
   reject an off-plane profile or an uncovered transition.
2. At a terminal plane of normal n, project each offset d of the
   section along the ruling t by subtracting t (n.d)/(n.t).
   This preserves the transverse profile exactly for that plane.
   Both examples now fail the span Jacobian check at both radii.
   Do not replace the check by sampling or widen the tolerance.

## Next decision

A new boundary station alone cannot justify the volume extension.
Replan the incident end cells together, retaining the trimming plane.
Require positive orientation, trace closure, agreement with a fresh
host export and a local surface bound before admission. Keep the
existing refusal until then. No relaxation of the owner tolerance is
requested.
