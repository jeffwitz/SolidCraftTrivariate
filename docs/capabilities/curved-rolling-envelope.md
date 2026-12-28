# Bounded rolling-ball envelope with exact support trims

**Capability.** `edge_ops::rolling::envelope::construct` takes the
[contact selection](curved-rolling-contact.md), its proof partition and a
positive longitudinal interpolation degree within the shared degree limit.
It returns one rational tensor Bézier patch in mm, both polynomial trim
curves in normalized support coordinates, the requested radius and exact
upper bounds for the contact and surface deviations. Controls are ordered
by station, then transverse arc coordinate. The proof count is independent
of both degrees. No input geometry is edited.

## Construction

Interpolate the six state coordinates, the half-angle cosine w and two
tangent coefficients per face in the same body frame. Dyadic rounding
only proposes coefficients. Compose the resulting parameter curves with
the **original** homogeneous supports exactly, obtaining A and B. Let C
be the fitted center and X = (A+B)/2 − C in radius units. Fit tangent
combinations T at A and B to the vectors X/w − w(A−C) and X/w − w(B−C)
respectively. Each T uses the two exact support derivatives along the
corresponding fitted trim.

For the transverse cubic take endpoints (A,1), (B,1). The interior control
next to A is ((1+2w)A+2T, 1+2w)/3 and similarly at B. Clear the denominators
with the product of both squared support weights. All four columns share
that gauge. This makes the boundary coincident with the fitted support
trim and the cross derivative tangent to the support, identically in the
station parameter. Positive control weights and strict column dominance
of the projected homogeneous derivative numerators prove global patch
injectivity and regularity, including the two rails. The two projection
directions use the patch chords and the exact frame metric. Integration
along a parameter segment preserves the dominance cones.

## Uniform physical error

Write a star for the exact isolated solution at a station. The contact
theorem and the derivative of each fixed-radius equation imply both
A*−C* and B*−C* are orthogonal to the center velocity. The minor circular
arc joining those directions lies on the rolling sphere envelope. The
guarantee concerns this sheet. It does not certify the full swept union.

1. Form the six residual numerators of the polynomial proposal exactly,
   before taking Bernstein hulls. Use positive lower bounds on all weights.
   For every proof interval restrict the six curves and require inclusion
   in its certified uniqueness box. In the corresponding weighted maximum
   norm the distance from the proposal to the true solution is at most
   ‖M F‖/(1−q), with M and q from that box. Convert component errors to
   physical contact and center errors e and c by enclosing both first
   derivatives on the same convex boxes. Take maxima over the path.
2. Bound w in [l,h], l positive. Put η = e+c and
   ε = η + sup|w²−X·X|/l. Then |w−w*| ≤ ε for w* = ‖X*‖.
   Require ε < l. The weighted middle control of the exact rational
   quadratic, relative to C*, is X*/w*. For each endpoint bound
   D = sup‖T+w(A−C)−X/w‖ with the common denominators cleared first.
   The corresponding error relative to C* is bounded by
   J = D + h c + (η+ε)/l. Here ‖X*/w*‖ = 1.
3. Elevating the ideal quadratic to a cubic gives a numerator error
   at each inner control at most (e+2J)/3, relative to C*. Its weight
   error is at most 2ε/3. The ideal point has unit distance to C*.
   Bernstein convexity therefore bounds the pointwise deviation by
   max(e,(e+2(J+ε))/3)/min(1,l). Multiply by the radius, round no
   acceptance decision to floating point and require at most `APPROX`.

An inconclusive proof, failed contact or continuation, nonpositive
weight, excessive degree or excess deviation refuses the whole patch.
Higher-order interaction, end closure, volume continuation and analysis
require their own checks. No change to physical tolerances or host commands.

## Replay

The seeded test checks 50 warped sources and their rotated, translated
and scaled copies, an analytic cylinder, weighted faces, refusal and
exact tangent-plane identities. The numerical oracle independently
intersects the two analytic offsets and compares full Cartesian points
at matching arc parameters. Sampling is a regression only.

```sh
cargo test --locked --offline --release --test rolling_envelope --test rolling_contact
cargo run --locked --offline --release --example rolling_contact -- --envelope 5 \
  tests/references/trihedral_saddles.json column0/patch0_layer0 0 00 1/5 4/5 2 512 > patch.csv
python3 tests/references/rolling_saddles.py patch.csv 1.412e-6
```

The example writes an exact diagnostic control table. The two reported
distance bounds apply to the unrounded controls.
