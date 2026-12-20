# Curved wedges behind the C5 blind floor: two distinct condition numbers

Claim, geometry and isolated operator only. [Freeze](blind-floor-prisms-protocol.md)
`c05bd116`, executable `eacf00d2`. No THB, stress result, new production
format, change of the article or modification of the published hex solid.
The [round study](mixed-bezier.md) did **not** substitute any floor cells.

![Exact outlines of the rear fill variants](blind-floor-prisms/floor.png)

## Same support region, not a cut through the pocket

Start with the complete [J3-R after recipe](recipe-cross-web.md), not the
standalone vertical pocket. The transverse spline stops at y=15 mm, leaving
material through y=23. The front bevel and both through-cut intersections
are elsewhere. The two end fans of the **material behind the blind floor**
are six quadrilaterals each (four adjacent to the spline plus two core
cells). Between them are thirteen ordinary slabs of four quadrilaterals.
Preserve the 34 footprint edges, the floor and back planes and all four
axial intervals (3, 3, 1.75, 0.25 mm). The 6,318 other hexes are untouched.
The latter thin layer is inherited from the perimeter segmentation; it is
not a physical requirement of the floor. No axial layer was removed here.

* H: recover every plug control net, station and floor incidence, with
  exact equality to all 256 archived J3-R blocks after orientation.
* A: keep the original band fractions 0, 1/3, 1/2, 2/3, 1. At each end
  bridge each arc to the opposite chord. First and last go to a **point**
  on that chord by a genuine triangle, not a collapsed quadrilateral. Each
  middle arc goes to one **interval** with a ruled quadrilateral. This
  leaves the central 208 cells unchanged. Each end uses two prisms and
  two hexes per layer, instead of six hexes. Only 48 original cells are
  replaced, by 32. The complete candidate would have 6,542 hexes and
  16 wedges, compared with 6,574 hexes. No tet is needed.
* E: same topology, four equal lanes. C: three equal lanes, either
  interior arc may carry the chord interval; choose the lower sampled
  maximum at each end among certified candidates. B: two equal lanes,
  four arcs joined to the chord midpoint. No internal pole. C/B change
  the inside of the plug only, not its mantle against the rest of the body.

## Map and coverage checks

For polynomial footprint edge C of degree n and opposite point A, let
`L(w)=C(0)+w(C(1)−C(0))`, `D=C−L`, `w=u/(1−v)`. The triangular chart is

\[
 F=(1-u-v)C(0)+uC(1)+vA+(1-v)^n D(w).
\]

The last term is polynomial including the vertex (homogenize the
Bernstein basis). The other two edges are straight. Sweep exactly along
the rear station interval. For certification, both derivative vectors are
tensor Bernstein polynomials in `w` and `(1−v)^(n−1)`: start with the
affine derivatives and add that second variable times `D'` and `wD'−nD`.
The latter has controls `−n D_i` for `0≤i<n`. This is a derivative
envelope, not the Jacobian of a collapsed quadrature chart. Compare the
square with a unit-side equilateral triangle (second derivative column
`(2 F_v−F_u)/√3`); the raw right-reference maxima are also archived.

With S an upper bound on planar squared Frobenius norm and D a lower
bound on squared determinant, the two squared singular values lie
between the roots of `x²−Sx+D`. Use the largest control norm squared
and the smallest oriented cross product over all pairs of derivative
controls (require positive). Subdivide if needed. To bound κ₂ by k,
check `k² S² ≤ D(k²+1)²` and bracket those roots between
`max(length)²/k²` and `k² min(length)²`. All inequalities use rationals,
including the equilateral norm squares. The grid selects the bound to
try, **not** the verdict. An independent pointwise rational evaluation at
the selected grid station refutes the lower integer bound for each row.

Internal edges cancel in opposite directions after exact degree alignment;
the unmatched oriented cycle is identical to H, including edge clocks.
The same axial intervals therefore induce the same mantle interfaces, no
hanging nodes. Each section is an oriented disk assembled by the ordered
chord chain with positive Jacobians; winding one on the unchanged simple
boundary and zero outside gives coverage without overlap. This is a
geometric and trace-parameter match, not a mixed native export. Positive
quadrature of all volume maps agrees with the independent exact Green
integral of the boundary times thickness to relative <1e−10. For C5:
area 343.689256713 mm², plug volume 2749.514053705 mm³.

## Measurements

[C5](blind-floor-prisms/C5.json) · [half scale and cyclic frame](blind-floor-prisms/motion.json)
· [39 mm depth](blind-floor-prisms/depth.json). Full candidate records
include both C choices, proof counts, per-layer maxima and eigenvalues.
Map maxima are sampled, except for the integer intervals, which are
proved on the closed cells. Counts and stiffness refer to the plug only.

| Variant | Hex + wedge | Max κ₂(J) | Proved interval | Max at turns | Free components | κ₂(K) q9 | κ₂(DKD) q9 |
|---|---:|---:|---:|---:|---:|---:|---:|
| H | 256 + 0 | 22.001 | (22,23] | 22.001 | 6,021 | 5919.79 | 638.22 |
| A | 224 + 16 | 17.170 | (17,18] | 6.292 | 5,373 | 2700.31 | 636.01 |
| E | 224 + 16 | 16.786 | (16,17] | 6.314 | 5,373 | 2994.75 | 764.10 |
| C | 164 + 24 | 17.170 | (17,18] | 6.656 | 3,861 | 3320.81 | 838.92 |
| B | 104 + 32 | 21.554 | (21,22] | 8.060 | 2,349 | 2984.65 | 721.82 |

**A is the only simultaneous improvement on both stiffness ratios.**
In A the worst cell shifts out of the turns to the unchanged 0.25 mm
layer in the regular band. Its four layer maxima are 6.292, 6.292,
4.387 and 17.170. E improves the map further but not the scaled operator.
B removes 46.875% of the plug cells, but the last thin layer now limits
it at 21.554. It would only save 120 of 6,574 cells over the whole part.
None of these changes addresses the old global limiting rim cell.

The operator is a **local diagnostic**, not the previous fitted global
THB system. Use C0 quadratic Bernstein Q2 on squares and P2 on triangles,
times axial Q2. No affine correction or loading. Same isotropic E=70 GPa,
ν=0.33. Eliminate all components on the mantle shared with the retained
solid, leaving the floor and back free. K is the resulting SPD stiffness;
`D=diag(K)^(−1/2)`. Cholesky without perturbed pivots and extremal
numerical eigenpairs pass on all 30 assemblies. Largest relative change
between Gauss orders 6 and 9 below 0.00082%. Raw κ drops by about 54%
in A, **scaled κ only by 0.35%**. The different bases and dimensions make
neither a timing prediction nor a stress test. The exposed geometry and
one extra depth are not validation across arbitrary pockets.

The cyclic physical frame permutation and half-scale control reproduce
both spectra ratios within 1e−8 relative. At depth 39 mm, H/A sampled κ
are 25.67/17.17, raw 5918.28/2694.01 and scaled 644.02/641.81. Only A
passes both ratios at both orders in all three runs. No tuning to stresses.
Before THB, compare H/A on the complete part with consistent lifts and
new probes on both sides of the blind lip at fixed positive offsets. A
smaller local K condition does not qualify the re-entrant stress.

## Replay

Use [the fitted Python/MKL environment](../../scripts/experiments/recipe_field/README.md)
with both `recipe_field` and `recipe_hex` on `PYTHONPATH`, from the root:

```bash
export F=$PWD/scripts/experiments/recipe_hex A=$PWD/build/floor-replay
mkdir -p "$A"
python -m unittest -v test_floor_prisms
python "$F/floor_study.py" "$A"
python "$F/floor_plot.py" "$A"
```

Tests: 50 seeded affine triangle sweeps and rotated, translated and
rescaled copies, independent analytic singular values, a curved Green
area, derivatives, malformed chains, poor shapes and changed edges.
