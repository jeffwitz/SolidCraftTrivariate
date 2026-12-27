# Claim · Horizontal face loads on three public histories

Freeze before face solves. Compare the public counterbored_plate under
1 MPa on the seat of feature-3, flange_6_holes on the top of feature-2,
and rounded_pocket_blind on the complete floor, including its contributors
if composite. The last two are transfer controls after the seat.
Clamp the full underside z=0. E=210000 MPa, Poisson ratio 0.3. All
other faces free. Original histories from the December 27 ordinary
part review. No editing or displacement of these references. Confirm
bidirectional solid differences against independent SolidCraft STEP.

Compare half the work and the relative Euclidean norm of vector displacement
differences over the union of interior parent samples at u,v in {0.25,0.75}
and physical z at 0.35 and 0.8 of each height. Use all points, no exclusions.
Reference comes from quadratic tetrahedra on SolidCraft STEP with constant
pressure by surface quadrature and no bed. Check the same probes. Target
bulk sizes 4, 3 and 2 mm with local refinement towards the loaded face
(minimum h/4 near the seat, h/2 on the larger loaded faces).
Keep the last pair, reporting any resource or containment failure.
Cubic target spacings 6, 4 and 3 mm. Require per body relative force
imbalance <=1e-8, energy and displacement discrepancies <=0.5% and final
FEM changes <=0.5% for both. Retain all failures and unstable references.
No stress or population claim. No automatic route change.

## Separate continuation after unstable reference

Original final FEM pair failed the displacement stability gate on all
three bodies (1.23334%, 0.61760%, 1.33911% respectively). Preserve it.
Before further solves, append 1.6 and 1.4 mm using the identical size law
and 155000-node cap. Judge the final pair only, on identical probes,
same thresholds, with the original 3 mm field and an additional 2 mm
field. Missing levels are indeterminate. No stress claim.
