# Circle contacts of transverse side planes

In the orthonormal section frame of a circular wall, two ordered parallel side
planes at ordinates strictly inside the circle each meet the left semicircle
once. `left_circle_contacts` returns the point and signed half-angle parameter
of each crossing. Rotating or permuting the frame transports the same chart.
Inputs use exact rational millimeters after host quantization.

For ordinate difference divided by radius, q, the ideal parameter is
t=q/(1+sqrt(1−q²)). Rational roots give the exact crossing. For irrational
roots a rational square-root interval encloses t. The simplest rational
inside the available parameter budget gives a point lying exactly on the
circle. Since the parametrization has speed 2R/(1+t²), multiplying the
largest possible parameter error by 2R bounds the Euclidean point error in
millimeters. Each bound is at most APPROX. Coincident or reversed contacts,
tangencies, missing crossings and invalid inputs are refused.

All incident charts must use the same event. A vertical trace extruded from
the event gives the same error bound at every axial height on the straight
wall. Any transition to the unmodified plane needs a separate coverage and
map certificate. This primitive certifies only the crossing points and their
straight axial extrusions; it does not certify a Boolean body, a rolling
fillet, its STEP shell, or an analysis space.

The historical crossed-tool Boolean splits paired Bernstein spans at exact
levels. Its bounded NURBS counterpart synchronizes four full graph profiles
on a shared ordinate partition. The centered box/cylinder constructor
requires a through-cylinder. None directly accepts a native pocket with an
existing floor and upper fillet as an operand. The travelling-bore family
already uses half-angle parameters and homogeneous arc middles. Its bounded
variant keeps clipping lines fixed and bounds the deviation of its rounded arc
from a specific circle. Here the original cylindrical wall stays exact, with
the error carried by the new transverse trace. The Steinmetz charts apply to
equal-radius crossed through-bores and do not supply a blind floor.

Run `cargo test --profile iter --locked --offline --test transverse_circle_contact`
for both desktop witnesses, 50 seeded translated and scaled section frames,
an independent exact squared-distance check, and near-miss refusals.
