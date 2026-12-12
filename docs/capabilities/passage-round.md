# Capability: local reentrant passage fillet

Select one complete straight host segment joining a floor or roof and a
side of the same transverse profile. The merged horizontal presentation
uses one representative. Resolve the matching member by its design
lineage and verify both host endpoints in either direction with HOST_MATCH.
The passage_round edit stores the wall feature and both supporting parent
identities. Replay checks incidence again. Missing, ambiguous, reshaped
or previously consumed supports must refuse. No whole-contour propagation.

The floor chart must be an unweighted bilinear band with parallel transverse
sections, full domain and constant height. Its width varies linearly.
The wall strip must match the new trace exactly under affine restriction.
Require a positive radius smaller than available height and entrance width.
The added chart is a biquadratic section swept linearly along the segment.
Its free sides parameterize the quarter circle in setback coordinates
through the rational split (1/5,2/5). Contact sides use linear parameters
so two rectangular subfaces suffice. End sections remain exposed. Existing
parents stay byte-identical.

For width W(d), use horizontal setback r W(d)/W(1) and vertical setback r.
For a wall of slope m the ideal horizontal setback in a constant-depth
section is r sqrt(1+m²). For every point along the arc the deviation from
this sweep is at most r |W(0)/W(1)-1| + r m²/2. Store the rational bound
in millimeters and reject values above APPROX. This bound is relative to
the current native wall. It excludes upstream construction errors.
Exact trace and orientation checks apply even for bounded sweeps.
The section has a simple boundary and monotone depth. Require the exact
span Jacobian certificate with possible zeros on the two tangent rails
and the arc join. No mechanical admission follows from this certificate.

Run the transverse_profile_cut integration test with filter
passage_rounds_after_crossing. Check 50 generated rotated, scaled and
translated cuts, both cap polarities, clearance and repeat refusals,
replay and split STEP. Intersections beyond the first segment, transitions
to adjacent rounds and chamfers are outside this capability.
