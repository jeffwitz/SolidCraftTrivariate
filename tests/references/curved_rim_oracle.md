# Independent curved-rim geometry references

These are geometric regression references, not a coverage or convergence
claim. `edge_treatment_curved.rs` invokes the public `treat_edges` operator.
It does not use a construction helper to obtain the expected geometry.

## Removed normal-section area and first moment

Let `a` measure material-side distance from the original wall and `b` measure
depth from the cap. A symmetric chamfer of size `d` removes the triangle
`a >= 0`, `b >= 0`, `a+b <= d`. A convex fillet of radius `r` removes the part
of `[0,r]^2` outside the quarter-disc centered at `(r,r)`.

The removed area `A` and its first moment `M = integral a da db` are:

| Treatment | A | M |
|---|---|---|
| Chamfer | `d^2/2` | `d^3/6` |
| Fillet | `r^2*(1-pi/4)` | `r^3*(5/6-pi/4)` |

For example, the fillet upper boundary is
`b(a)=r-sqrt(r^2-(a-r)^2)`. Integrating `b(a)` and `a*b(a)` from `0` to `r`
gives the two values above.

For a circular bore of radius `R`, the circumferential length at distance
`a` is `2*pi*(R+a)`. The removed volume is therefore

`V_removed = 2*pi*(R*A+M)`.

For an outer circular rim, it is `2*pi*(R*A-M)`. Omitting the first moment
would reproduce a straight-edge formula and give an incorrect curved-rim
oracle even though the radius and section profile are correct.

For a closed convex regular profile of perimeter `L`, the material-side
normal-coordinate Jacobian is `1 +/- curvature*a`. Its tangent makes one
complete turn. Hence the corresponding formula is

`V_removed = L*A +/- 2*pi*M`.

The sign is positive for a bore and negative for a convex outer rim. This
formula is used only while the normal band stays injective; that property
belongs to the production geometric certificate, not to numerical sampling.

## A genuine noncircular PH cubic witness

One quarter of the test contour is

`c(t)=(3*t-t^3, 3*t^2)`, `0 <= t <= 1`.

Its derivative is `3*(1-t^2, 2*t)` and its speed is exactly `3*(1+t^2)`.
The cubic Bezier controls are `(0,0), (1,0), (2,1), (2,3)`. Four quarter-turn
rotated copies, translated successively to `(0,0)`, `(2,3)`, `(-1,5)` and
`(-3,2)`, form a closed convex G1 curve. It is not a circle: the curvature
varies within each piece.

The perimeter is exactly `4*integral_0^1 3*(1+t^2) dt = 16`.
Each translated quarter contributes local signed area `9/5`, and the four
translations contribute polygonal area `13`. The total is `101/5`.
Uniform scale `s` changes these values to `16*s` and `(101/5)*s^2`.

The test submits one genuine degree-three NURBS entity with constant positive
weights and nonuniform knot intervals. Its rational unit normal allows an
exact offset. This witness distinguishes general rational-normal handling
from an operator that recognizes circles only.

## Independent numerical checks

- `multiblock_volume.rs` decodes the stored homogeneous control nets and
  evaluates the quotient derivative directly. It does not call the kernel
  evaluator, volume report, planner or geometric certificate.
- Rational coordinates use Gauss-Legendre quadrature of order 24. Named
  witnesses compare order 24 and 32. Polynomial directions use sufficient
  exact quadrature order for the determinant degree.
- `curved_rim_boundary.rs` independently evaluates the newly tagged treatment
  surfaces. Circular witnesses satisfy `a+b=d` for chamfers or
  `(a-r)^2+(b-r)^2=r^2` for fillets, with both contacts in the prescribed
  section. Inverse rigid placements are performed independently of the
  kernel transform implementation.
- Sampled determinants and boundary points are diagnostics. They never
  replace the production certificates.
- Geometry tolerances in these tests are numerical oracle tolerances:
  `2e-8 mm^3` times uniform scale cubed for volumes, and `2e-10` in the
  unplaced section equations. They do not alter production tolerances.

The seeded generator contains 50 cases without filtering accepted outputs:
different stock dimensions, bore centers/radii, heights, both cap sides,
both operations, proper axis rotations, translations and scale factors
`1/2`, `1`, and `2`. Source construction and semantic selection are checked
before the treatment acceptance gate. An additional rational spatial
rotation puts the cap normal away from every coordinate axis.

## Qualification checkpoint (2026-12-01)

Implementation and qualification were paused when the requested architecture
changed to native NURBS parent volumes with preserved knot placement. This
reference suite is saved as a checkpoint; it is not a claim that all its tests
pass or that arbitrary NURBS edge treatments are supported.

- The 50-case circular-bore treatment corpus passed, with a retained log.
- The four named circular-bore states passed in the first debug run.
- The rational spatial-pose witness passed for both treatments. That run's
  final tool result was observed, but no durable log was captured.
- The projectively equivalent face-trace regression passed all three tests.
- The whole-body PH witness returned `ArithmeticOverflow` during construction
  at size `1/8`; its source and request were not weakened. Successful primitive
  PH tests do not establish successful whole-body PH treatment.
- The outer-circle result passed its absolute expected-volume assertion, but
  its volume-change assertion failed because the independent source-volume
  quadrature did not resolve the source's extreme radial parameterization.
  This is an unresolved oracle limitation, not an accepted geometry failure.
- `curved_rim_step_oracle.py` is an unqualified partial script. Its reference
  metadata writer and export coverage remain incomplete; it has not validated
  a STEP file in this checkpoint.

### Outer-circle source quadrature diagnosis

The unchanged source is a radius-5 circle extruded to height 8, whose expected
volume is `200*pi = 628.3185307179587 mm^3`. The cubic radial profile cells use
small boundary weights of roughly `132` to `144` against interior weights
`24000000000`. The resulting projective radial Jacobian is concentrated in a
thin parameter layer. Increasing direct whole-cell Gauss order does not yet
resolve it:

| Order | Independent raw source volume (mm^3) |
|---|---:|
| 24 | 100.00209999753315 |
| 32 | 100.00369599235621 |
| 64 | 100.01455988133974 |
| 128 | 100.05779013017376 |

The treated result and the reported removed volume are consistent with the
analytic reference, but subtracting this under-integrated source makes the
apparent volume change positive. No tolerance, fixture, or production
geometry was changed to hide that discrepancy. A future independent oracle
must account for the projective parameterization, for example by exact radial
integration or an extrusion boundary integral after independently checking
the extrusion structure. No such replacement was implemented before pause.
