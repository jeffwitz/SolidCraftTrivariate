# Longitudinal edge treatments on a crossed rectangular cut

The longitudinal edges at the junction of the rectangular cut and the
circular blind pocket are reentrant. The existing straight exterior-edge
constructor removes a wedge in one convex material parent. Treating a
reentrant edge rounds or bevels the void and adds a strip of material. Its
end must share a trace with the cylindrical pocket wall or pocket floor.
Passing another edge selection to the exterior constructor would give the
wrong solid.

On the saved crossed document the whole-stock cap constructor also refuses
the outer contour at a fillet radius of 1/32 mm: the upper layer has no
plain axial span. Filtering out the remote treated layer for the lower cap
still exceeded the native homogeneous integer capacity. That change was
discarded. Replacing the existing circular opening treatment replays the
crossing and is a distinct, supported operation.

A construction for longitudinal cut edges needs a local fill bounded by the
two selected cut faces and a certified terminal trace on the intersected
pocket surface. Preserve separate semantic identities for the opposite
sides of the cut and distinguish shared construction seams from real rails.
Test added volume, replay, shell incidence and the STEP against an
independent Boolean oracle before admitting this class.

## Lower longitudinal rails on the compact construction

The lower edge at z=7/2 mm is below the circular floor at z=15/4 mm.
A z-setback less than 1/4 mm does not reach that floor. Requiring a
terminal trace on the cylinder for this lower edge would be too strong;
the upper edges and lower edges have different end conditions.

Nevertheless each lower rail in the saved bounded-event example consists
of two non-collinear segments. For the lower-y rail their successive XY
endpoints, read from the native homogeneous corner controls, are
(0,7/2), (2824/901,3153/901), (4,7/2). The slopes are -1/5648 and
1/1560. The opposite rail is reflected about y=4. The intermediate
vertex is the certified shared contact of the original crossed
construction projected along z. Unifying the two faces as a plane or
continuing a single constant-normal circular section past this junction
would change the specified geometry. Both rails add material. The
existing exterior-edge constructor subtracts material. The existing
section corner constructor edits an extrusion's generating profile and
the current crossing builder requires the transverse sketch to be a
rectangle.

The old audited-block edge request already identifies a pair of semantic
faces and a piece index. In the native feature history the available
treatment selection is a wall feature and one cap side. Both lower rails
would have the same wall feature and cap side. Neither rewriting the
author's rectangular sketch nor putting an edge index in the wall-feature
string defines a replayable selection. A distinct history operation
using the existing design-edge request needs a persistence decision for
`native_feature_v1`.

A minimal next construction could fill a straight rational-contact rail
with a certified ruled strip between its terminal planes, prove positive
added volume and close its attachments. For the bounded-event case,
handle the intermediate mitre explicitly and preserve the original trace
outside the setback. The two rails on the saved document need this second
step even though they are below the circular floor.
