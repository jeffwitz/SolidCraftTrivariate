# Can a curved triangle replace a three-hex fillet before U-splines?

**Claim, C5 only, separate from the manuscript.** A conforming displacement
can cross all the tested cell-type interfaces. That is not equivalent to
resolving the stresses where the cells were replaced. Do **not** substitute
the cheaper discretization for local stress assessment on these results.

[Original freeze](mixed-bezier-protocol.md) `038df7c2` · [FEM supplement](mixed-bezier-rim-protocol.md)
`20fd7828`, `4dd0ebf7` · [four-prism supplement](mixed-bezier-trace-protocol.md)
`016ce6c9` · [replay](../../scripts/experiments/recipe_field/README.md#curved-triangles-before-smoothing-c5-experiment-only)
· [scores, fractions not percentages](mixed-bezier/scores.json) · [data](mixed-bezier/)
· [stop and options](../blockers/2026-12-20-mixed-rim-stress.md).

![Curved fillet sections and mechanical comparison](mixed-bezier/comparison.png)

## What was actually replaced

Start with [J3-R](recipe-cross-web.md) and [the adapted pressure and travel
control](recipe-dirichlet.md) at the L3 **field** hierarchy. H uses its q4
P4 and U4, not the unadapted pressure run or a different U lift. The two
intersecting spline removals, blind floor, entrance bevel, base and loaded
plateau are retained. The whole outside round is the design operation that
already has a triangular cross section. Its 222 original hexes (74 strips,
three quads per meridian) have level zero; the field on the 6,352 retained
hexes keeps its existing refinement levels. The round accounts for only
778.457 mm³, approximately **0.47%** of the solid. None of the A/B lines
runs in it. The comparison is not about an arbitrary tetrahedral mesh or
a new spline construction at the intersection.

| Field | Hexes | Wedges | Tetrahedra | Free P | Free U | Trace and partition |
|---|---:|---:|---:|---:|---:|---|
| H | 6,574 | 0 | 0 | 375,660 | 373,945 | two independent quadratic intervals per leg, shared endpoint |
| W | 6,352 | 74 | 0 | 369,888 | 368,173 | one quadratic, exactly restricted onto each pair of subfaces |
| M | 6,352 | 66 | 24 | 369,888 | 368,173 | W except for a three-tet staircase at each of the eight tapers |
| R | 6,352 | 296 | 0 | 373,884 | 372,169 | H's piecewise legs, four smaller triangles per meridian |

W/M have **nonmatching face partitions** and strongly constrained conforming
traces. They are not face-to-face meshes exportable without constraints.
R has matching rectangular subfaces, more cells than H, but fewer unknowns.
All variants are C0 between cells; no smoothness assertion, T-spline or
U-spline. No penalty, cut cell, discarded sliver or imposed H displacement
inside the part. Each of the 12 fitted solves re-equilibrates the full solid.
Only W/M share the retained constrained stiffness. R has its own assembly.

## Geometry and regularity, distinct from field quality

For dimensionless `u,v ≥ 0`, `u+v ≤ 1` take

\[
 f=(1+v)/(1+v^2),\quad r=uf,\quad h=v(1+r).
\]

With origin O, outward endpoint S and top endpoint T at each station,
interpolate O,S,T linearly along `t` and use
`X=O+r(S−O)+h(T−O)`. The radius scales both legs equally. They have linear
clocks; the diagonal maps to `((1−v²),2v)/(1+v²)` on the unit circle.
The inverse is `v=h/(1+r), u=r/f`. Conversely the disk condition gives
`v² ≤ (1−r)/(1+r)`, hence `u ≤ 1−v`. The sweep is monotone and has the
same endpoints at every r as the original strip, so the existing miter
cover is preserved, including its ties. The denominator `1+v²` has positive
Bernstein coefficients on the prism and on every restricted simplex:
the affine v has nonnegative vertex values, and the constant term is 1.

The meridional determinant is `f(1+r) ≥ 1`. If the radius is R₀ and
`L(r)` the axial length, the oriented 3D determinant is at least
`R₀² min L`, **including the closed edges**. Reverse the reference
orientation where needed; the Duffy map is solely an integration device.
For conditioning, `1 ≤ f ≤ 5/4`, `|r_v| ≤ 1`, `|h_v| ≤ 3`; the inverse
meridian derivative has absolute entries bounded by `[[2,1],[1,1]]`.
The miter shear magnitude is at most one. Thus

\[
 \kappa_2^2 \le (16R_0^2+L_{max}^2)(7/R_0^2+2/L_{min}^2).
\]

The H archive digest and its exact corner incidences, [the new rational
checks](../../scripts/experiments/recipe_field/rim_geometry.py) and the
end pairing establish the assumptions for this file. For each of 296
hexahedral leg panels, `X_h−W_h L` for bilinear target L is checked in
rationals at a unisolvent tensor grid of degree one higher than the stored
face in each direction. The two intervals cover `[0,1]` on each leg.
The exact quadratic restriction matrices are checked independently by
subdivision. The three tetrahedra are the regions `t ≤ v`,
`v ≤ t ≤ u+v`, and `t ≥ u+v`; their reference determinants have modulus
one, and the maximum product of squared Frobenius norms of the affine
map and inverse is 30. R uses the actual leg breaks and diagonal midpoint:
four positively oriented triangles with matching edges whose areas sum
to the full triangle. Their Jacobian ratios and additional affine norm
factors are included in [the exact witnesses](mixed-bezier/geometry.json).
These are proofs on the admitted replacement, not a new global quality
threshold or a proof that a STEP mesh is identical to the design.

## Spaces, loads and numerical checks

On W use triangular Bernstein P2 times axial P2, 18 scalar coefficients
per isolated wedge. A quadratic tetrahedron alone cannot restrict to a
full Q2-by-direction trace (6 vs 9 coefficients; e.g. `u²t²` is missing).
For M write a parent polynomial as

\[
 F(u,v,t)=F(u,0,t)+F(0,v,t)-F(0,0,t)+uv\,B(t).
\]

Keep the two-leg extension exactly. Replace **only** the last term by
its P2 tetrahedral interpolant from edge midpoints on each simplex. This
is not an ordinary ten-node tetrahedral element: the higher-degree leg
terms depend on shared data. On a leg the interpolated term vanishes;
on either end triangle it reproduces the quadratic there. Tetrahedral
neighbors share the interpolated face values. The union of vertices and
edge midpoints supplies 18 independent sites including three diagonals.
The off-leg polynomials actually change, not just the quadrature. R uses
one triangular P2 times axial P2 per child, 15 meridional modes compared
with 6 on W and 19 on H. Sharing is by topology, not proximity.

As for H, complete affine modes with the physical map interpolation defect
weighted by shared vertex-gradient fits. The defect vanishes on the
bilinear legs. End and internal restrictions and the fitted stencil at each
shared vertex agree; removed hex junctions cannot remain hidden degrees
of freedom. This produces a **lifted** field, not a pure polynomial on
rational geometry. Positive denominators, bounded inverse Jacobians and
piecewise smooth basis functions give finite element stiffness entries.
Numerical evidence for rank and integration is separate from this fact.

Use the same small-strain isotropic elasticity (`E=70,000 MPa`, `ν=0.33`),
fixed base, all other faces traction-free except the planar top. P loads
that top with 1 MPa. U removes pressure and imposes `u_z = −1.235415760… µm`
pointwise there with free sliding. Use `a(u,v)=∫ ε(v):C:ε(u)` and either
`−p∫ v_z` or zero right-hand side on the appropriate homogeneous test
space. Eliminate the prescribed coefficients, reconstruct the reactions
on the full matrix. Retained hexes use Gauss 4; replacement cells use
collapsed Gauss 6 and 9 (primary). No re-marking from stresses.

| Changed region only | Lower det J (mm³, rounded down) | Conservative κ₂ upper (rounded up) | Sampled maximum κ₂ q9 |
|---|---:|---:|---:|
| W | 4.2830 | 15.09 | 4.732 |
| M tetrahedra | 4.2830 | 80.66 | 11.156 |
| R | 0.2676 | 183.34 | 30.004 |

Do **not** extend H's κ₂ ≤ 50 certificate to M or R. The conservative
bounds above do not establish that limit. The earlier threshold was not a
gate for this test. The complete q9 volumes are 166,926.14258 mm³ (the
retained hex quadrature is q4), against J3-R 166,926.14555 mm³. Across
all twelve solves: positive SPD factorization without perturbed pivots,
peak RSS <9.4 GiB, maximum reported affine defect <7.2e−13, relative
free residual <2.4e−13, force imbalance and work defect <3e−14. Maximum
relative q6/q9 response change <1.7e−8 and local tensor change <2.9e−5.
The largest sampled q9 displacement gap over changed interfaces is below
3e−18 mm and an extra random-coefficient check gives <1.7e−13 in unit
coefficients. The largest sampled U vertical trace deviation is <1.4e−18 mm.
These are numerical checks, not bounds on the mechanics error.

## Global and previously exposed A/B results: pass

Reference P energy 1.894483679 N·mm, reference U reaction magnitude
4,490.425627 N, **different** whole-body FEM load cases. The four entries
per load are relative von Mises differences in percent on A 0.50, A 1.00,
B 0.50, B 1.00 mm in that order. Identical physical coordinates,
2,224 sites per line; no nodal averaging, no change to the original peak
or equal-budget verdicts. Relative norms are `100 ||x−y||₂/||y||₂`.

| Field | P energy N·mm | P diff. % | P lines % | U reaction N | U diff. % | U lines % |
|---|---:|---:|---|---:|---:|---|
| H | 1.894916 | 0.02283 | .475 / .572 / .461 / .599 | 4487.822 | 0.05798 | .583 / .626 / .598 / .663 |
| W | 1.894820 | 0.01775 | .474 / .572 / .461 / .599 | 4492.891 | 0.05491 | .585 / .634 / .602 / .664 |
| M | 1.894820 | 0.01774 | .474 / .572 / .461 / .599 | 4492.774 | 0.05230 | .585 / .633 / .601 / .664 |
| R | 1.894883 | 0.02107 | .475 / .572 / .461 / .599 | 4489.752 | 0.01500 | .582 / .628 / .599 / .663 |

Differences this small do not rank the methods. In particular the U reaction
changes by ≈6 N between the original and new fine FEMs. W and M save 5,772
free components vs H (1.54% in P); R saves 1,776 (0.47%). No matched-cost
claim and no evidence of an advantage over immersion.

## Where the cells changed: the local test does not pass

Each sector has 5 angles × 2 radii × 3 longitudinal fractions, **1,980**
points in straight strips and **240** at the tapers. These are point-set
norms, not volume integrals. Each pair below is **full tensor / von Mises**
in percent; tensor norms use all nine components. The FEM spread is the
same norm of coarse minus fine divided by fine. The decision uses the
**tensor** spread, not the smaller of the two. The 5% screen is a sensitivity
check, not an error bound. No shifted or dropped station.

### Original test, L4/L5: all four groups unresolved

| Load / region | FEM spread | H vs L5 | W vs L5 | M vs L5 | R vs L5 (follow-up) |
|---|---:|---:|---:|---:|---:|
| P straight | 7.18 / 2.66 | 6.16 / 2.41 | 14.43 / 4.28 | 14.44 / 4.29 | 11.73 / 3.54 |
| P tapered | 24.62 / 11.92 | 21.74 / 11.85 | 40.81 / 16.22 | 38.98 / 16.41 | 34.26 / 13.43 |
| U straight | 33.31 / 17.45 | 28.37 / 14.69 | 45.24 / 22.27 | 45.30 / 22.30 | 36.41 / 17.41 |
| U tapered | 28.89 / 17.77 | 29.64 / 17.42 | 40.00 / 19.67 | 36.78 / 18.08 | 33.42 / 17.94 |

The first L4 locator returned a negative barycentric coordinate at site
1506 even though its forward coordinate residual was tiny. It was rejected
before reading stresses. [Strict readback](../../scripts/experiments/recipe_field/rim_fem.py)
checks the candidate quadratic tetrahedron hulls and inverts their maps.
One L4 and two L5 rim owners changed. All rim points had a single strict
numerical inverse; all old P4, P5 and Uref tensors were reproduced, maximum
absolute discrepancy zero in the recorded environment. [Audit](mixed-bezier/fem.json).
The FEM and fitted bulk geometry are distinct discretizations.

### Independent supplementary STEP meshes

[F0](mixed-bezier/F0-refusal.log) and [F1](mixed-bezier/F1-refusal.log)
were both refused **before** solving. Sizing on the platen perimeter alone
left the openings coarse. Their areas (3067.506 / 3067.859 mm²) and volumes
(166951.736 / 166950.349 mm³) missed the unchanged 0.01% domain gate.
G0/G1 superpose the previous opening size control. Same STEP, quadratic
isoparametric tetrahedra, no A/B enrichment, full-body solves. Both meshes
went through the existing numerical curvature repair (77 / 75 nodes) before
factorization. They are a sensitivity control, not exact CAD. Area 3066.9543
mm² on both; volumes 166926.488 / 166926.500 mm³. Maximum physical inverse
residual <4.3e−14 mm. Free residual, balance and work gates passed.

| FEM | Tetrahedra | Free P / U | P energy N·mm | U reaction N |
|---|---:|---:|---:|---:|
| [G0](mixed-bezier/G0.json) | 136,802 | 645,156 / 627,552 | 1.893957 | 4485.695 |
| [G1](mixed-bezier/G1.json) | 205,832 | 955,962 / 927,121 | 1.893924 | 4484.422 |

| Load / region | FEM spread | H vs G1 | W vs G1 | M vs G1 | R vs G1 |
|---|---:|---:|---:|---:|---:|
| P straight | **3.00 / 1.01** | **4.76 / 1.22** | 14.78 / 4.18 | 14.79 / 4.18 | 11.48 / 2.83 |
| P tapered | 9.96 / 4.78 | 17.79 / 8.11 | 43.36 / 15.80 | 41.26 / 16.11 | 34.25 / 11.18 |
| U straight | 15.01 / 6.73 | 18.03 / 7.89 | 48.60 / 21.03 | 48.64 / 21.06 | 33.83 / 12.76 |
| U tapered | 14.84 / 6.53 | 21.23 / 10.97 | 45.29 / 18.23 | 40.95 / 15.45 | 33.15 / 14.12 |

Only P straight clears the FEM spread screen. W, M and R all **fail** there:
tensor difference >10% and >2 percentage points above H. R meets both VM
criteria there but this does not repair the tensor failure. The other three
groups are **unresolved**, not wins, losses or extrapolations. In particular
the test does **not** rank tetrahedra against prisms at the miters.

## Direct comparisons not relying on the FEM

On the tapered stations alone, the difference M−W relative to W is
21.60 / 10.33% in P and 19.49 / 10.33% in U, despite a 0.117 N difference
in U reaction. These are differences between two solutions, not errors to
truth. With the original leg partitions restored the relative full-tensor
distance to H falls in each group (W → R): P straight 13.20 → 10.83%,
P tapered 35.00 → 29.26%, U straight 46.54 → 32.82%, U tapered 42.75 →
30.89%. **Closer to H does not prove accuracy.** The interior space and
its lift also change, so the trace alone is not identified as the cause.

Area-weighted RMS of `(σ₁−σ₂)n` on the **same 980 mm²** of contact legs,
using both one-sided gradients, MPa. In M split the integration at each
true diagonal, combine squared norms weighted by area, not averages of RMS.

| Load | H | W | M | R |
|---|---:|---:|---:|---:|
| P | 0.1454 | 0.2660 | 0.2643 | 0.1978 |
| U | 1.2913 | 1.5502 | 1.5334 | 1.3682 |

[Per-interface RMS, maxima and gaps H/W/M](mixed-bezier/jumps.json) ·
[R](mixed-bezier/split-jumps.json). M includes W–T, T–T, T–H, W–W and W–H.
The largest sampled traction jump is not a continuous peak bound. The
stress difference near the prescribed/free transition must not be used
for fatigue qualification. Neither higher continuity nor a future
U-spline extraction repairs missing modes by definition.

### Evidence and limits

`0cadc7d2` W/M solver; `e4167bab`, `f5d485b3` probe reader and owner check;
`166abe78` R solver; `1a3fb710` R trace readback; `3c25b03e` focused tests.
50 seeded rational meridians and their translated, cyclically rotated,
scaled and reversed copies, an analytic sheared quarter-disk affine work
patch, off-diagonal mode and rejection checks. In a test-only oracle the
middle tetrahedron was initially evaluated outside its face; the retained
extrapolation counterexample shows why each polynomial must be tested on
its actual simplex. No tolerance changed. These are element checks, **not**
50 additional whole parts. `make check` passed and `make check-published-geometry`
replayed 255/255. No production, licensing, or manuscript change.
