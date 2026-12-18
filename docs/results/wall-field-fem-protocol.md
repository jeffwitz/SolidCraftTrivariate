# Claim: mechanical check of the fitted lift and local corrections

Freeze at d900e2d5 before solving. Rounded 7/64 end fan only, the materialized
net and wall-first physical lift hashes recorded previously. Use the job,
independent archived enriched P5, transfer plane and known 2224-station lines
of [matched five](mixed-matched-five.md), same material and clamp. Plane A
first, B reserved until code freeze, both previously published. Check hashes;
use the archived FEM tensor check. Keep its unresolved 1 mm A peak location.
No claim about whole body maxima or generality.

Compare actual fitted cubic extraction (raw then constrained P), then add
compact physical Q2 transverse THB corrections to P around **both** projected
x extrema of the second opening recovered from its terminal sweep joins.
No FEM, station or stress driven marking. Anchor each local frame at the
geometric tip; start with 2 mm knots in ±6 mm, truncate dyadically inside
±4, ±2 and ±1 mm. Use a straight-depth quadratic spline. Remove only
unresolved small supports by a fixed 0.001 volume fraction screen. No
changes to fitted geometry. Assemble all cross terms. No equal-cost claim.
Compare two integration orders at final depth, retain intermediate failures.
Use archived mixed THB depth five as a **separate** control, not the lift.

Use the prior protocol: volume and load area within 0.1%, energy within 1%,
relative free residual and imbalance <1e-8, direct stress profile von Mises
relative L2 and peak errors <=5% on all four lines; same lobe and <=0.75 mm
motion on both 0.5 mm lines. Report tensor errors too. Between final orders
require energy change <0.2%, profile L2 changes <2%. No extrapolating at
missing stations. Use tensor-product order 4 interior face Gauss points on
all 1145 working contacts, including prisms. Independently evaluate both
sides. Require max tensor and normal traction differences <=1e-5 MPa and
coordinate mismatch <=1e-7 mm. Report wall/reentrant subsets. No smoothing,
no assertion of numerical evaluation at the singular rail itself. Mark any
unresolved test indeterminate, not passed. A smooth but inaccurate field
fails. No raster, performance or solver qualification claim.

## Independent continuity control after fitted comparison

After the reported fitted failures, before measuring any new archived
jumps, retain those failures. Re-evaluate the *separate* mixed16 archived
immersed solution (different geometry fit, published profiles). Test both
traces at 4x4 interior Gauss points on each neighbouring background leaf
fragment including coarse/fine transitions. Use the same 1e-5 MPa tensor
and traction criteria. Include the empty background, identify this as a
continuity check of the extension, not a second fitted solve. Re-evaluate
profiles and report the published energy; no new FEM or immersed solve.
