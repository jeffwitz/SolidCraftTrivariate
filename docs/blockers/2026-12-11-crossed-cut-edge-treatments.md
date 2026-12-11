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
