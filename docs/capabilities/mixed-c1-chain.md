# Mixed C¹ chains and loaded patch checks

Capability · opt-in experiment. [Constructor](../../scripts/experiments/mixed_c1/chain.py),
[dense solver](../../scripts/experiments/mixed_c1/elastic.py),
[analytical tests](../../scripts/experiments/mixed_c1/test_chain.py).
Join regular [five-cell charts](mixed-c1-chart.md) across entire outer sides,
not separate meshes coupled by a penalty. No new CAD format, imported mesh,
immersed field, MLS, stress averaging or production solver change.

![Chain of reflected macro-charts, solved stress and independent reference](figures/mixed-c1-chain.png)

In the section y=0 each triangle is shared by a tetrahedron above and
part of a hex (H) or a prism (P) below. The sampling path is at y=−1/2,
not on those triangular interfaces. It crosses H/P, P/P and H/H. The
bottom plot is a manufactured change of curvature, **not** a notch test.

## Geometry and admissibility

`Chain(spans, shape)` takes at least two rational `Span(width,a,h,b,bend)`
with width, h, b positive and 0<a<1. Stretch the original template over
successive axial intervals [sᵢ,sᵢ₊₁]. Alternate the side of the prism peak
(`Shape.first_peak_right`); adjacent high sides must agree on b. Two low
sides share a hex interface only, two high sides share both a hex and a
prism interface. Reflecting x also swaps the first two local embedding
directions to maintain positive orientation. Cones above y=0 are separate
except for base incidences. Slabs have disjoint interiors and meet on the
stated traces, so the single-chart coverage argument applies per slab.
These are supplied incidences, not matches inferred by proximity.

In the common strip coordinates p=(x,y,z), let f start with zero value and
slope, continue those data at each break and have second derivative twice
the specified bend on each interval. For orientation-preserving nonsingular
M, translation o, cᵧ,c_z ≥ 0, W=1+ρx positive at both ends, use

    Φ = o + M (x, y + f(x) + cᵧ max(0,y)², z + c_z max(0,z)²) / W.

This map is C¹ and injective: recover x first from x/W, then y,z separately
by strictly increasing scalar inversions. Its Jacobian determinant is
`det(M) (1+2cᵧ max(0,y)) (1+2c_z max(0,z)) / W⁴` before the cell embedding.
Thus no closed-span zeros, overlap or additional tolerances. Reject invalid
parameters, unmatched high sides and missing jet identities. Exact means
rational construction on supplied coordinates; not a fit to a host body.

## Cross-chart space and dimension

Use the single-chart P4 numerator decomposition H=Q, P=Q+z²R,
N=Q+y²T, F=N+αy²L², C=P+y²T+βy²z² over W². For each transverse pair
(j,k) of Legendre degrees choose the full axial C¹ spline of degree
4−j−k in Q. Degree zero or one means **one polynomial on the full run**;
higher degrees use interior knot multiplicity degree minus one. For R do
the same with degree 2−j−k only on connected high-side pairs; singleton
prisms use one interval. T, α, β stay local. Unequal widths are built into
the common coordinate, not imposed as equal local parametric speeds.

Across a hex side Q must match in value and first derivative. This costs
15+10 independent constraints. Where the upper prism touches, the extra
condition for z²R reduces to matching R and its first derivative (6+3).
These conditions are necessary on the open faces and sufficient on their
closures. Thus n charts with m high-side pairs have dimension

    57n − 25(n−1) − 9m = 25 + 32n − 9m.

Independence follows by restricting first to H, then to P, N, F and C
and using the independent axial splines. `audit()` checks differences of
**each** column, including absent keys, and geometry numerators modulo
the square of the interface plane. Common W and invertible DΦ carry this
identity to physical first jets. Physical quadratics belong because W²
clears their denominator with total degree ≤4 and they meet these jets.

`local_controls(i)` returns the original nonnegative 57-function evaluator,
physical geometry controls and a signed change of basis to global modes.
Use those controls, not the evaluator's auxiliary geometry. Reflection
uses canonical local order for conversion, oriented frames for integration.
The chain solver evaluates these same spaces directly in signed modal
coordinates, not a nonnegative globally extracted U-spline basis. More
than 35 global columns can touch a single cell; restrictions need not be
locally independent there. Some low axial degrees couple a whole run.
No scalable preconditioner, THB nesting or arbitrary junction fan claimed.

## Mechanical check, not a convergence study

For homogeneous isotropic linear elasticity, `solve` takes E>0, −1<ν<1/2,
Gauss order ≥5, body and traction callbacks returning (points,3,cases),
and a caller-set full relative residual limit. Nonzero balanced loads only.
Assemble physical gradients per cell (Duffy on simplex factors), outward
area vectors on exterior triangles only and volume forces. No Dirichlet
values, interior tractions or prescribed displacements. Scale with the
scalar H¹ Gram factor, project out six rigid moments, require a positive
reduced spectrum and check **unprojected** equilibrium. `condition` is
for this scaled and projected system, not the raw stiffness. Dense binary64
only. Regularity gives bounded gradients and finite integrals, not exact
quadrature or a guarantee for every distortion.

Three manufactured load cases use σn on the complete exterior. In original
physical coordinates: unit σXX, pure bending σXX=−Z, and uX=(X−X₁)₊²
where X₁ is the first physical join. The last case also needs a body force
−2(λ+2μ)eX downstream. Its stress is continuous with a real slope break;
an unbroken global quadratic cannot reproduce this test. Rotated/scaled
copies transform loads and normalized positions. The oracle compares raw
tensors, not recovered stresses, at a separate order-three volume rule;
it checks both traces on every face. Relative test guard 1e−8 on residual,
normalized max component error and jump (per-load scale max(1, sampled
absolute peak)), energy rescaling and order sensitivity; absolute 1e−8 on
face coordinates and mixed absolute/relative 1e−8 on displacement traces.
These probes are not whole-domain accuracy bounds. The C¹ identity is exact.

Fifty seeded chains of two to five charts and translated, cyclically rotated,
scaled copies use order eight. The illustrated chain also uses order ten,
exact local transfer/rank checks and a shear-only variant with independent
half-work V/(2E) and ∫Z²dV/(2E) from sectional moments. Tests include
nonpositive widths, mismatched peaks, poles, wrong turns, unbalanced forces
and slope-only seam defects. Input recipes are not edited on refusal.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=$PWD/scripts/experiments
/usr/bin/python3 -s scripts/experiments/mixed_c1/test_chart.py -v
/usr/bin/python3 -s scripts/experiments/mixed_c1/test_chain.py -v
MPLBACKEND=Agg /usr/bin/python3 -s scripts/experiments/mixed_c1/draw_chain.py docs/capabilities/figures/mixed-c1-chain.png
```

Python 3 with SymPy, NumPy, SciPy and Matplotlib for the figure. Still open:
fit a boundary-preserving transition into a genuine cavity, qualify singular
rails separately and validate stress concentration under independent loads.
