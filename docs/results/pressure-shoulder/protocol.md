# Claim · Directional resolution of loaded height transitions

Follow-up to 2026-12-27-annular-pressure and the fixed traction diagnostic.
No further parameter search on the plate. Decide the mechanism here.
Use the actual optional cubic solver. Change analysis knots only,
retain strong shared traces and do not change any CAD or body controls.
No stress acceptance or default change.

## Independent controls

Use concentric SolidCraft cylinders on z, millimetres. Stock radius,
through radius, seat radius, total height, seat elevation respectively
(14,3,6,10,4) and (18,4,8,12,6). First control for direction, second
for transfer. Stock, through cut and top recess in that order. Require
the same two-way STEP check as the installed review. E=210000 MPa,
nu=0.3. Clamp underside and apply 1 MPa on the seat only. Check
resultant against analytic annular area and reaction imbalance <=1e-8.

Independent axisymmetric Q2 FEM on three rectangular meridian blocks,
with hoop strain and radial integration weight. Use 16 and 32 elements
per block direction, quadratic grading towards the step in r and z.
Compare half external work and relative Euclidean vector displacement
error at every original parent station from the face study (two by two
by two, convert radial displacement to Cartesian). Require both final
FEM changes <=0.5%, energy and displacement both <=0.5% for the joint
candidate on each control. Preserve every failure and refusal.

## Fixed recipe

Target spacing 4 mm. Start with --resolve-load including its one-hop
marking and doubled height subdivision. Test that baseline, planar
grading alone, height grading alone and both on the first control.
On the second use the baseline and both. Insert simple knots at 1/4
and 1/16 of the end interval approaching the loaded level from either
side and in the chart directions transverse to incident step walls,
including traces ending there. Use common trace identities. The joint
candidate is fixed in advance, regardless of directional ranking.

Only if the joint candidate passes both independent controls, run it
once on the public counterbored_plate body of the previous native study
at the same 4 mm target. Compare all 320 probes and half work against
the same independently graded FEM pair (bulk 2.4 and 2 mm). No changes
to its references, thresholds or face groups. No exclusion near the
edge. Keep the prior failed gates. Failure on either control or the
plate stops the accuracy study. No further tuning on those cases.
