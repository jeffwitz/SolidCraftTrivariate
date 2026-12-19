# Mixed C¹ macro-chart: a regular fitted transition

Capability · exact experimental construction, not a production volume type.
One hexahedron H, one prism P, three tetrahedra N,F,C. This is a local
existence construction for **simultaneous** physical C¹ across all their
internal faces, including two triangles meeting one uncut hexahedral face.
It does not accept arbitrary existing cells and it is not the cubic U-spline
extractor. Unlike [vertex jets](mixed-vertex-jets.md), no extrinsic physical
blending, projection or numerical evaluation is required to prove a join.
[Constructor and tests](../../scripts/experiments/mixed_c1).

![Section and gradient along a path](figures/mixed-c1.png)

Left: the *reference* section y=0. The lower rectangle belongs to H on
the negative side, two tetrahedra on the positive side. The upper triangle
belongs to P and C. Right: an extracted scalar field along a different,
transverse path, not stress data or a proof by sampling.

## Inputs, coverage and regularity

Exact rational data only. Coordinates are in a common **macro** frame p=(x,y,z).
Choose 0<a<1, h,b>0. In y=0 define A=(0,0,0), B=(1,0,0), D=(0,0,-1),
E=(1,0,-1), C₀=(0,0,b). Extrude ABED and AC₀B to y=-1 (H,P). Cone the
triangles ABD, BED and AC₀B to S=(a,h,0) (N,F,C). Each positive-y section
is a translated scaled copy of the triangulated base. Together with the
negative-y extrusion this proves coverage without overlapping interiors.
The six face pairs, in the coordinates **after local orientation**, are:

| Pair | Macro plane |
|---|---|
| H/P, N/C | z=0 |
| H/N, H/F, P/C | y=0 |
| N/F | L = z+1−x−(1−a)y/h = 0 |

All are full facets except for the two restrictions of H's upper face.
The topology supplies the incidences. No identification by proximity.

`Chart(Recipe(...))` requires an origin o, a positive determinant frame M,
covector l, shear direction d with l·d=0, projective parameter ρ, and two
optional turns c_z,c_y with c_z d_z,c_y d_y ≥ 0. Put t=l·p and W=1+ρt;
require W>0 at all vertices, hence everywhere. The physical geometry is

    S(p) = p + d (t² + c_z max(0,z)² + c_y max(0,y)²)
    Φ(p) = o + M S(p)/W(p) = N(p)/W(p).

The shear preserves t. Along any line parallel to nonzero d the scalar
line coordinate has derivative 1+2c_z d_z max(0,z)+2c_y d_y max(0,y) ≥ 1
on the whole line, so the shear is injective (zero d is trivial). Projective
scaling has inverse q ↦ q/(1−ρ l·q) in the positive chart. Thus Φ preserves
coverage and is C¹, with determinant det(M) times that line derivative divided
by W⁴. Local element maps prepend positive affine embeddings. No singular
rail. Turns permit a genuine second derivative break in the geometry.
Reject failed shape, pole, orientation, turn, normalization or jet checks.
No approximation or tolerance; no edits to an input model.

## The space and why the dimension matters

Choose **total** P4 in macro coordinates, not arbitrary Q4 on the box.
The scalar field is q_K(p)/W² on each cell with q_K in P4. Across each
common plane g=0 require q_i−q_j divisible by g². This exactly matches
values and first jets, since W is common and positive. Conversely a zero
value and first derivative on an open face imply this polynomial
factorization. Multiplying by the same invertible DΦ⁻ᵀ gives matching
physical gradients. Edge and vertex limits agree through connected stars,
including AB. There is no requirement that two *local* normal coordinate
speeds or shears be identical. In general charts the corresponding rule
is to transport the full first jet by the Jacobian of the chart transition.

The whole admissible numerator space has the following unique description:

    H = Q                     P = Q + z² R
    N = Q + y² T              F = N + y² L² α
    C = Q + z² R + y² T + y² z² β

Here Q ∈ P4, R,T ∈ P2, and α,β are constants. Indeed F−N has both y²
and L² as factors and C−P−N+H has both y² and z². The corresponding
linear factors are coprime. This also proves sufficiency and the dimension
35+10+10+1+1=57. This is not a single quartic continued rigidly across
the patch. In particular **degree four is the first total degree allowing
an independent change on the diagonal** under these assumptions: the term
y²L² would vanish identically in degree three. This is not a universal
minimum degree for other topologies, denominators or macro subdivisions.
The first-derivative trace can have total degree three in the polynomial
numerator, not an arbitrary biquartic trace. Tangential and normal data
cannot be chosen independently around an edge without compatibility.

Every physical quadratic P(Φ) has numerator W²P(N/W) of degree at most
four per piece and is C¹. This includes constants, the geometry itself,
rigid motions, affine strain and physical bending. The denominator square
is a constructive choice, not a general necessity theorem.

## Nonnegative independent extraction

Normalize z,y,L by their maximum absolute vertex values and denote their
coordinates r,s,v. Start with all monomials of total degree ≤4. Replace
a power u^i by ((1+u)/2)^i, except for r,s with i≥2: use
u²((1+u)/2)^(i−2), split with separate keys for either side. In the upper
half only replace the shifted s²,v² product by s²v², split also by side of
L. It is zero below y=0; the lower half retains its separate unsplit mode.
Each split has a double zero on its cut. On each cell the 35 local modes
are triangular in total degree with nonzero leading factors. Therefore
local independence implies independence of all 57 global columns, and the
dimension argument above proves completeness. `represent` performs that
triangular expansion and refuses disagreement of shared coefficients.

Divide by W², scaling all nonconstant numerators by min(W)²/35. Replace
the constant column by the complement to one. Reject a zero constant
coefficient in the expansion of W², which would spoil independence. On
any active cell each raw factor is an affine function with vertex values
in [0,1] or the square of a fixed-sign affine function of magnitude ≤1.
Bernstein product and elevation average control products, so each raw
coefficient lies in [0,1]. W² has coefficients ≥ min(W)². With only 34
other active modes the complement stays strictly positive. Scale choice
is for existence, **not** optimized for conditioning.

`extract(cell)` supplies the 125 box, 75 triangle×line or 35 simplex
Bernstein rows (degree four in each factor); each stores a positive
homogeneous weight and rational normalized sparse coefficients summing to
one. Multiply a row by the global scalar controls, or by each of `xyz`
to get local Euclidean geometry controls. The 35 active functions per cell
do not span the whole 125-dimensional box space. This restriction is what
makes the triangle/rectangle trace agreement possible without degree eight.

## Checks and non-goals

From the repository root with Python 3, SymPy 1.12, plus Matplotlib for the figure:

```bash
export PYTHONPATH=$PWD/scripts/experiments
/usr/bin/python3 -s scripts/experiments/mixed_c1/test_chart.py -v
MPLBACKEND=Agg /usr/bin/python3 -s scripts/experiments/mixed_c1/draw.py docs/capabilities/figures/mixed-c1.png
```

Fifty seeded instances and their rotated, translated and uniformly scaled
copies: full-face symbolic value/gradient checks, nonzero curvature freedom,
all ten physical monomials, nonnegative extraction and transformed geometry.
Additional exact checks on a generated pair reconstruct the polynomial net
from every Bernstein row and compute local rank. A pure bending test on
another pair verifies the chain rule for displacement (−XZ,νYZ,
(X²+ν(Z²−Y²))/2) with ν=1/3, giving only σXX=−EZ in isotropic elasticity.
This is an analytical representation test, not a stiffness solve. Reject
C⁰-only perturbations, dependent/incompatible data and invalid geometry.

No arbitrary cavity fit, sparse support across a network of such patches,
conditioning, quadrature or mechanical validation on the crossed opening.
The clamped, singular and sharp physical cases of that body need separate
analysis. Never use a continuity count alone for mechanical acceptance.
