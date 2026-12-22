# Exact moving contact of a lateral profile and a cylindrical wall

In the orthonormal frame of a pocket, take a radius R, center (cx,cy),
and two rational Bézier spans with homogeneous section controls (Y,Z,W).
The cutter extrudes along x. The spans must increase in height and remain
in strict left-to-right order inside |Y/W−cy|<R. Opposite degrees may
differ. The normalized Z and W controls must agree after degree elevation
and constant gauge normalization. Positive Bernstein bounds certify height
monotonicity, separation, the open semicircle, and positive output weights.

`circular_crossing_rails` lifts each span to a shared 3D curve. In the
input parameter it checks whether S=(RW)²−(Y−cyW)² is a polynomial square.
For S=H² with certified positive H, the output control functions represent
(cxW−H,Y,Z,W). Thus the cylinder and the swept cutter evaluate to exactly
the same physical point at each parameter. This identity is algebraic on the
whole span. No additional error tolerance or numerical root fit is used.
Frame rotation and translation transport the homogeneous vectors; units
are millimeters on quantized inputs. Each span is regular since z increases
strictly. No volume regularity or analysis status is implied by this curve
certificate. Separate spans need independent endpoint/interface checks.

A failed square or positivity certificate is a refusal. Some
curves may become rational under a different common parameter. This
predicate concerns the supplied parameter; it does not prove a global
impossibility.

## Native floor and fillet witness

Recovered from `a5c5b722`, with input weights checked **before** elevation.
The [closed sketch](../../tests/regressions/transverse_profile/crossing_curved_rails.json)
has two oppositely traversed cubic sides. In the pocket frame, the known
independent solution is `t = 1/4 + u/12`, `z = 7/2 + 3u/4`,
`y = 4 ± 2t/(1+t²)`, `x = 4 − (1−t²)/(1+t²)`. It crosses the
old floor at `u = 1/3`. The reported controls are normalized by each
initial weight. The order and derivative tests use the convex hull of
Bernstein coefficients on `[0,1]`, including endpoints. An inconclusive
bound refuses the pair without publishing the other curve. The adapter
neither constructs sectors across that floor nor qualifies a volume.

Run `cargo test --profile iter --locked --offline --test transverse_curved_rails`.
The fixture and 50 seeded pairs are checked against the analytic solution
in translated, scaled and rotated frames, including a non-unit projective
gauge. Also check unequal degrees, invalid weights, reversal, tangency,
coincidence and a monotone quadratic without a square root in the input
parameter. The adjacent [straight-plane contact](transverse-circle-contact.md)
may use a certified bound; this moving-rail operator is exact or refuses.
