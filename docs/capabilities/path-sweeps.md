# Capability: tangent spatial station sweeps

`stations::sweep` lifts an L1 section, in an orthonormal rational start
frame, along positive line legs (`Line` or an explicit tangent `LineTo`)
and tangent circular arcs. Give each bend a unit normal in the transported
material plane, a positive radius and a half-angle tangent in (0,1]. Any
sequence of bend planes is allowed. `filleted_path` also accepts an open
polyline plus interior radii when leg lengths and turn sines are rational,
turns do not exceed a quadrant, and setbacks `r tan(theta/2)` leave positive
straight lengths. Unsupported radicals refuse; no sampled fit. A closed
path must return to the exact start pose. No implicit periodicity.

## Proof on the emitted body

Transport rotates the tangent and inward normal together, leaving their
binormal unchanged. The cross-sectional coordinates do not spin. On an
arc with half-angle tangent `t`, angular velocity is `2t/(1+(st)^2)`.
The material radius is `R - inward dot (x,y)`. Require strict clearance
of all rational control projections; a refusal reports the support needed
for this sufficient test, not a purported optimum for the curved boundary.
The unwrapped polar inverse gives strict separation by each station plane.
A common join plane separates each adjacent pair, including a closed seam.
For all non-neighbours prove a strict gap on a projection of their complete
swept control hulls, subdividing the station curves as necessary. A failed
proof reports `indeterminate` and the segment pair, not a sampled collision.
These checks plus L1 and exact shared traces give orientation, injectivity
and material coverage. One L2 parent per chart across the entire chain.

All requested paths in this class have zero path-construction error on the
quantized input. If and only if exact encoding exceeds i64, an open chain
can use one common binary station grid (2^28) in a continuous homogeneous
gauge. Impose no rounding on volume controls. Over the section control box
and each entire leg, bound Euclidean displacement by
`(max |delta H|_1 + max |H/W|_1 max |delta W|) / min W_new` using Bernstein
controls and box corners. Report the maximum as `matrix_error_mm`; require
at most `APPROX/100`.

If that grid still overflows on an open chain, fit **whole-leg**
coefficients to one shared restriction lattice before giving up. The
number `m` of subdivisions is the one used by the final parent assembler,
computed with the original speed bounds. Choose a common denominator D
using the largest section control numerators, the largest component sums
of absolute matrix products and the signed storage limit. Prefer multiples
of complete prefix denominators including the subdivision factors. This
is a grid proposal only: always encode and check the actual parent nets.

In lattice units choose the second quadratic control `Q=P+m A`, and the
last `R=2Q-P+m² B`, with A and B rounded componentwise to integers. Then
subarc i starts at `P+2iA+i²B` with its middle control displaced by `A+iB`;
all restricted coefficients are integral on the same grid. For straight legs retain the incoming axes and weight, and use translation
increments divisible by `2m` to allow elevation. Otherwise even a tiny weight drift can overflow the affine endpoint encoding at STEP sewing. Carry each endpoint into
the next segment exactly. No change of angle to a more convenient rational,
no rounding of individual subarcs. Thus inserted knots remain exactly
removable on the STEP copy. Compare to the **original** continuous gauge,
not the first rounded attempt. Apply the same full-domain budget, weight,
separation, orientation, incidence and spatial conditioning checks below.
If storage, geometric validity or error cannot be certified, refuse. The
existing exact and single-round successes take precedence unchanged.

After rounding, re-prove distant separation and require the signed divided
difference along every generator projected on the material plane normal at
s to be positive for every s and t. Clearing the positive weights leaves
a bilinear divided difference times a quartic normal. Check degree-five
Bernstein coefficients in s at both endpoints of t and all four section
box corners. The diagonal proves strict closed-span orientation. Bound
spatial conditioning independently, by L2 for exact rigid lifts and full
3D Bernstein enclosures for rounded maps. The restriction lattice can
first use a sharper proof for the complete leg. Relative to the ideal
orthonormal material frame, enclose the first two column errors by
`(max |delta axis|_1 + max |delta W|)/min W_new`. For position error E,
`W_new E = delta H - X delta W`. Differentiate this identity, bounding
first derivatives by degree times maximum consecutive control differences,
using the original bounds on |X| and speed and the certified bound on |E|.
Divide the derivative error by the **minimum** ideal speed. The sum e of
the three column error bounds dominates the spectral perturbation of the
frame; for e < 1 certify the original block diagonal section/speed factor
on the actual restricted spans at `SHARED_MAX_KAPPA * (1-e)/(1+e)`.
Otherwise use the full stored-net test. Separate orientation and global
separation checks are mandatory in both cases. An unresolved bound is not
certified at `SHARED_MAX_KAPPA`; mechanical admission remains deferred.

`cargo test --profile iter --offline --locked --test path_sweeps`: 50
seeded designs, Guldin and inverse checks, motion and scale, near-pole,
U-return, seam, sketch join, non-quadrant and wide-coefficient controls.


The path suite also retains the previously overflowing two-bend perforated
plate, preserving its requested angle, conditioner, STEP export and native
revision. `cargo test --profile iter --offline --locked --lib
stations::path::rounded::lattice_tests` checks 50 seeded designs plus
transforms against analytic turn positions, restriction grid identities,
an excessive shear and an unrepresentable envelope.
