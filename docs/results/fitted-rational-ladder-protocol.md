# Claim: fitted rational ladder on two rounded atlases

Freeze at 240abe97 before any new elasticity numbers. Rounded bridge 66
`866349447648fbbe341d10e18897dd1467e59056143f971e38b60bcc504127c1`
and rounded 7/64 fan 54
`471878964dd6644511375b975292d99d36575ad811e6ecb228c718941ae41f16`.
Same archived load, clamp, units, P5 tensor and stations, hashes and gates as
[wall-field-fem](wall-field-fem-protocol.md). No prescribed C1 physical lift,
background or fitted geometry changes. Hold B for code freeze. Both sections
are previously known controls, not blind independent shapes.

Nested spaces before clamp: native rational extraction; all local cubic
Bernstein numerators sharing only boundary values across entire contacts;
then midpoint knot insertion on long tensor directions (maximum control
polygon length across a conforming strip >= 1/8 largest control extent;
exclude triangular in-plane strips at this stage); then every direction.
Simple knots inside tensor charts except transverse strips touching a
triangle (triple knots to match the four C0 cubic triangles). Through-prism
direction remains tensor. Common positive rational denominator. No FEM
marking or changes based on measured results. Record actual free counts,
not target counts. Cap at 220k free vector DOFs per run. No guarantee of
equal cost, THB adaptivity or preservation of inter-chart map smoothness
in the enlarged field. Order 6 per child, 9 primary on last level for
sensitivity, surface order 16. Use double precision SPD direct solve.

Check transfer of affine coordinates, clamp, equilibrium and all original
contacts with separate one-sided stresses at 4x4 interior Gauss points;
include added knots in a separate jump diagnostic. Report maxima and
area-weighted RMS. Retain the strict 1e-5 MPa tensor and traction gate,
1e-7 mm coordinate gate, 1e-8 relative residual and imbalance, 0.1% volume
and area, 1% energy, 5% each VM profile and peak, 0.75 mm and side on
both half-mm lines; A 1 mm position unresolved. Energy change <0.2%, VM
profiles <2% at final orders. No smoothing. No qualification of singular
map integrals by sampling, global maxima, conditioning, asymptotic rate,
generality or production. Record failures and unavailable checks as such.

## Secondary diagnostic, frozen after the uniform bridge failure

The primary ladder and gates stand. Large old-face jumps on highly sheared
ends motivate **one additional branch** from the long-strip level on
both atlases. Not a held-out prediction. At each tensor cell face centre
mark a long, non-triangular tangential strip if the absolute cosine of
the angle of that tangent to the cross-face derivative exceeds 0.99.
Union across contacts. Add simple knots 1/32, 1/8, 7/8, 31/32 there;
leave other strips as in the long level. Same cap, q6/9, same independent
controls. Compare both profiles and jumps, no claim of optimality or of
THB. Keep a failure and stop if neither distribution qualifies.
