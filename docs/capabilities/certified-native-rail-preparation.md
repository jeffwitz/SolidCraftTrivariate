# Certified span preparation for polynomial C0 displacement

Kind: Capability.

## Inputs and geometry

Use a replayed, audited native NURBS body with existing constructor evidence
of injectivity and material coverage. Each homogeneous weight must be
positive. Store no temporary cuts in the native body. Analysis preparation
closes an exact tensor grid under the oriented affine interface maps and the
bounds of design-side regions using the existing native conforming-view
restriction routines. If a restricted integer control net overflows, certify the
original span and restrict its homogeneous controls in arbitrary precision
before numerical evaluation. Budget, domain and extraction failures still
refuse the operation. Native parent degree and homogeneous controls are
independent of the displacement field.

The cached geometry has to match its reconstructed definition. Native
structure validation checks the rational traces, each rectangular region and
the cover of each side. Interface coorientations must be opposed. NURBS
volume validation guarantees at least C0 continuity at interior knots.

## Trial space and incidence

Each restricted cell carries a triquadratic polynomial displacement with one
scalar coefficient at each of its 27 tensor interpolation nodes. Nodes within
a parent are keyed by exact parent coordinates. An interface maps the nine
trace nodes per cell by its specified axis permutation, reversals and
interval scaling. The normalized rational node sets on both sides must
coincide. A mismatch refuses coupling. Physical point proximity plays no
role in ownership. Every introduced knot is temporary.

## Geometry plan

Native constructors can inspect each extracted span with
`BezierCellView::map_class`. The certified path requests
`NurbsBody::certified_spans` on demand. A source certificate applies to the
exact target bounds by restriction. Only incident descendants inherit a
singularity. No material, solution or job is needed for classification.
The solver translates geometry into field constraints and quadrature.
Regular cells use Gauss, simple rails use transverse Duffy, and simple
vertices use pyramid Duffy. A single collapsed trace of either certified
order uses transverse Duffy and one common displacement. For a simple
pole the linear bound already ensures finite energy. The tie enforces a
single physical value. Multiple rails including a collapsed trace are
outside this profile. See [paired FEM checks](../reviews/geometry-plan/README.md)
with 600, 3,888 and 12,168 free displacement DOFs.

## Volume certificate

On each cell use the exact tensor Bernstein representation of the homogeneous
Jacobian numerator N = det(H_u,H_v,H_w,H). The physical normalized-cell
Jacobian is N/W⁴, where W is bounded above and below by the largest and
smallest positive homogeneous weights. A candidate rail is a complete
parameter edge on which every coefficient of the restricted numerator
vanishes. This profile admits regular cells, disjoint parallel simple rails and
either a single certified simple or quadratic pole or a single simple vertex per cell. Some crossing rails pass the mixed corner sector fallback below.
Collapsed faces, interior folds and unproved positivity remain refused.

The proof permits up to six successive binary halvings along cycling axes.
A closed regular proof leaf must have strictly positive coefficients. A
singular proof leaf has one incident rail, zero coefficients on that rail,
and strictly positive coefficients everywhere else. In its transverse inward
coordinates (s,t), the Bernstein representation of s+t has an identical
zero pattern. The minimum and maximum of the finite positive coefficient
ratios bound N/(s+t). The dyadic affine leaf maps and the weight bounds
preserve positive finite lower and upper constants in the original cell.
The proof gives positive inward derivatives on the entire rail, including
its endpoints. A matrix of rank at most one has a zero cofactor matrix,
so its determinant cannot have these first derivatives. On each certified simple
rail the geometry has rank exactly two.

Each active polynomial parametric gradient is bounded on its cell, and
the bounded geometry derivatives have bounded cofactors. The physical
stiffness density, including the volume measure, is thus bounded by a
constant times 1/(s+t) near each rail, uniformly along its finite length.
This function is integrable over the two transverse coordinates. The same
bound applies to every pair of active field functions through
Cauchy–Schwarz. This is an admissibility argument for the volume bilinear
form. It provides no pointwise stress accuracy at a singular rail.

Named tests cover the original sharp and filleted native pockets. Generated
exact triangular maps with Jacobian 2(u+v) exercise chart reflections, cyclic
axis permutations, translations and uniform scalings. Negative examples include an uncollapsed double zero and a folded
region. Isolated vertices have a separate admission test below.

## Quadratic collapsed edge

For one complete edge, first verify all its homogeneous controls project
to the same point by exact cross multiplication with positive weights.
In inward transverse coordinates s,t require both numerator degrees at
least two. Require zero Bernstein coefficients for transverse index
sum below two and strictly positive coefficients everywhere else.
This is the support of (s+t)² in that degree, so comparison of coefficients
and the positive weight bounds give c(s+t)² ≤ det J ≤ C(s+t)² with c>0.

A freely varying edge trace can have infinite energy. Identify the three
Q2 nodal coefficients on the collapsed edge componentwise. The existing
incidence map carries the same equality across neighbors and refined
subcells. No proximity-based ties. Sum the corresponding values and
parametric gradients before inverse mapping in every sample, including
loads. Output still expands to the original 27 nodal slots per cell.

Let u run along the pole. The geometry derivative X_u and every constrained
basis derivative N_u vanish there. They are O(s+t) by smoothness of the
rational span with positive weights. Each term in cof(J) grad N contains
one such factor, so its squared norm divided by det J is bounded. The
existing transverse Duffy map then gives a bounded integrand times its
radial factor. No clipping, no claim of pointwise stress accuracy at the
pole. A noncollapsed quadratic edge or an unproved bound remains refused.

Tests cover 50 seeded transformed maps with determinant proportional to
(s+t)(s+2t), a noncollapsed double zero, Q2 partition of unity, gradient
sum, h refinement and preservation of the original control net.

## Simple isolated vertex

Require one zero corner coefficient and strict positivity of all others.
Comparison with the Bernstein coefficients of the sum of the three inward
coordinates bounds the determinant above and below by positive multiples
of that sum. The stiffness density grows at most as its reciprocal. Split
the cube by largest inward coordinate r into three pyramids. Each map
(r,rs,rt) up to axis permutation contributes r² to the measure, giving
an integrable O(r) bound for all Q2 pairs without constraints. The apex
is excluded from stress sampling. See the [desktop study](../reviews/stock-round-pole/README.md).

## Reception

Run `cargo test --locked --offline --lib mechanical_job::polynomial::space::`.
All five tests passed, including 50 generated simple-rail maps and 50 generated
two-parent stocks whose interface ends strictly inside a native knot span.
These stocks exercise oriented partial sides, translations, coordinate
permutations, rescalings and varying height ratios. Each produced three
temporary cells and 63 scalar DOFs while preserving both parents. Budget
exhaustion, inconsistent traces, incomplete interface cover and the named
Jacobian near misses were refused. On the sharp and filleted native
histories the same preparation yielded respectively 9 and 13 cells, 4 and
8 simple singular rails, and 123 and 171 scalar DOFs.

## Mixed corner sectors

The exact fallback applies to positive weights and a nonnegative numerator
net after the simpler classes fail. It excludes collapsed rails. For each
of the eight half cubes use inward distances from its outer corner.
If the corner coefficient is positive the determinant is bounded below
throughout this half cube. Otherwise a positive Bernstein coefficient
with inward indices e gives a lower bound proportional to the monomial
x^e because all opposite factors are at least 1/2.

Try exponents p_i in {1,2}, selecting one triple per corner. In each of
the six orders set x_i=y_i^p_i/2 with y in ordered coordinates (r,rs,rst).
The Jacobian of this substitution is r²s times the product of the
three factors p_i y_i^(p_i-1)/2. For every suffix of each order require
sum(p_i e_i) < sum(p_i) on that suffix for one positive coefficient
per order. Terms of total degree six or more can never qualify. This
exact integer test gives nonnegative powers in the upper bound on the
transformed reciprocal determinant including the volume measure. It
bounds every Q2 stiffness entry since cofactors and parameter gradients
are bounded. A missing witness refuses admission. Positive affine
restrictions preserve the bound since each inward distance on the source
is at least its child width times the like-oriented child distance.

The automatic rule uses those same oriented sectors and positive
weights. No extra mechanical unknowns. Integration points rounded to
a boundary are refused. Display samples avoid mixed singular corners.
The certificate establishes neither pointwise stress accuracy at a
junction nor a prescribed quadrature error. See the [planner sweep](../reviews/cap-plan/README.md).

The optional `edit_cap_for_analysis` returns the edit and its plan
together or neither. It uses the normal cap tolerances and refuses an
insufficient budget. Tests include 50 transformed crossing-rail maps,
50 translated, rotated and scaled stocks, inadequate budgets and a
noncollapsed double zero with divergent reciprocal determinant.

## Experimental axial grading and affine diagnostic

Use `solve_polynomial_native FEATURE JOB NEW_RESULT --certified graded --auto-continuity --desktop`
to compare with the same command using `--certified auto`. Only volume
integration changes. The default profile and CAD geometry remain unchanged.

On regular cells or cells with parallel rails, compare the central determinant
with the determinants at opposing face centers, along axes independent of
the transverse Duffy coordinates. Select the largest center/end ratio above
4³. Grade from that end by successive factors of four to depth
min(12, ceil(log₄(ratio))). Include the last interval down to zero. These
are allocation heuristics, not geometric tolerances or error bounds.
The affine interval changes preserve positive weights and cover the
entire independent axis. No additional unknowns. Vertex, sector and pole
rules stay unchanged. Nonpositive probe determinants or points rounded
onto a boundary are refused. A single midline may miss off-center layers
or a second problematic endpoint. No guarantee of stress convergence.
The seeded prism test checks 60 oriented rules and a boundary refusal.

Run `python3 scripts/native_analysis/affine_probe.py STUDY` on a native
polynomial Q2 study with feature.json, job.json and solution/result.json.
Requires NumPy, SciPy and 0 < Poisson ratio < 0.5. For each of three unit
uniaxial stress states compare the tensor Frobenius error at 27 interior
points per cell. The native control displacement is the exact affine
transformation of each Cartesian control, keeping its weight. Partition
of unity then reproduces affine fields wherever the map is invertible.
This diagnostic evaluates unconstrained interpolants. It does not construct
a global isoparametric trial space or validate the solved stress field.
