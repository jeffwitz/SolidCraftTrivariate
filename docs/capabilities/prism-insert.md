# U1T — A triangular material insert inside a protected terminal span

Kind: Capability, offline. Input is a **verified untreated** [U1](canonical-sweeps.md)
volume in its sketch frame, with one circular removal from the top, selected
by its wall's design ID. Output is a transient replacement for the incident
terminal spans. The removal is part of the U1 base; only the **edge treatment**
is localized here. This test operator neither persists a mixed body nor
pretends the bare native body contains the round. There is no new file type,
plug-in change, production fallback or solver selection. For native editing
and STEP use the separate [all-hex implementation](local-rim-surgery.md).

## Which triangle?

Let R be the bore radius, z the top elevation, a the radial increase and b
the wall setback. In a meridian take A = (R,z−b), C = (R+a,z) and
P = (R+a,z−b). A chamfer uses the affine triangle P,A,C. For a round let
a=b=s>0. P is the arc centre. **Keep the quarter disk**, not the void
between the old corner and the arc. On that void, a straight edge and the
arc have collinear tangents at each contact. A regular closed triangular
map with these as incident edges is impossible. A collapsed square or
linear radial fan with an angular parameter at its apex is not used either.

Use the closed unit right triangle, u,v ≥ 0, u+v ≤ 1. In units PA,PC set

```text
D = 1 − u²v/2,       B = 1 + uv + u²v/2,
X = u + u²v/2,       Y = v(1+u),       F = (X,Y)/D.
```

This is a rational cubic, not a polar chart. Its two legs are exactly affine.
The identity `X²+Y²−D² = (u+1)(u+v−1)(uv+v+1)` puts the hypotenuse on
the unit circle with the interior strictly inside. On v=1−u the derivative of X/D with respect
to u is `(1+u)(1−u²)/D²`, positive before the endpoint u=1. The other two
edges close this simple boundary. Direct differentiation gives

```text
D² DF = [[B,     u²(1+u)/2],      det DF = (1+u)B / D³ ≥ 1.
         [vB,    1+u      ]]
```

No corner is excluded. The map is one-to-one by boundary degree and positive
local degree. Since u²v ≤ 4/27 and uv ≤ 1/4, D ≥ 25/27 and B ≤ 4/3.
The squared Frobenius norm is at most `(2(4/3)²+1+4)/(25/27)⁴ < (7/2)²`.
The inverse is `D [[1/B,−u²/(2B)], [−v/(1+u),1/(1+u)]]`, of squared
Frobenius norm at most 13/4. Thus the transverse singular values before
scaling are in [1/2,7/2]. The degree-n Bernstein coefficients of u²v/2
are `i(i−1)j / (2n(n−1)(n−2))`; those of uv are `ij/(n(n−1))`.
Use n≥3 so the same formula also supplies the field's trace degree.

## Third direction and the two transitions

Use the original angular trace of the opening. Recover the common centre
and rational radius from the native controls and prove the circle polynomial
identity on each arc. Bound angular speed by coefficient ratios for
`cross(L,L′)/(R² W²)` in the common Bernstein degree, L the weighted centred
radius and W the angular weight. Require a positive lower bound l and upper
bound h. The azimuthal derivative is orthogonal to the meridian and its
length lies between R l and (R+a) h. In (u,v,angular) orientation the prism
determinant is `ab ρ θ′ det DF ≥ ab R l`, with ρ = R+a−aX/D. For a bevel
use DF=I. Bound the spatial condition number by the largest upper singular
bound over the smallest lower one, including the scaled transverse bounds.
A positive section determinant does **not** certify an arbitrary curved sweep.

Select a complete ring. Require positive setbacks, an interpolating terminal
knot, a straight ruled U1 span, strict height clearance, and the original
back rail strictly outside the enlarged radius. The two transition hexes
use the old bottom and outer faces without subdivision and meet along the
sweep of P to the far bottom corner. Their other two shared faces are the
prism's straight legs. Verify all five traces exactly by elevation and every
angular seam by equality of the complete meridian nets. The body cover
argument in U1R applies unchanged: the interior faces cancel, the simple
oriented physical boundary is the intended trimmed solid, and every local
degree is positive. Reject incomplete rings, mismatched clocks and unproved
maps. The hexes use `src/exact/box_bounds.py` on closed cubes (subdivision
limit 16); all three cells require det J > 0 and κ₂ ≤ 50. Subdivisions are
proof work, not new cells. The native input is read only on success and
failure. No projection, geometric tolerance, approximate offset or claim of
minimum cell count. The two hex variants use different transition maps and
different sufficient enclosures. An inconclusive bound is **not** evidence
of inversion.

## Tests and scope

Build `compiled_sweep` as in [U1](canonical-sweeps.md#reproduction). Use
NumPy, SciPy, gmpy2, SymPy and Matplotlib. The default tests are a subset.
For the full generator, transformations and mechanical checks:

```sh
PYTHONPATH=scripts:scripts/experiments SCT_RIM_FULL=1 OPENBLAS_NUM_THREADS=1 \
  python3 -m unittest discover -s tests -p test_prism_insert.py -v
PYTHONPATH=scripts/experiments/recipe_hex python3 scripts/manual_atlas/local_rim.py build/rim
PYTHONPATH=.:scripts/experiments/recipe_hex python3 scripts/manual_atlas/prism_meridian.py build/rim
```

Retain all 56 controls and their transformed copies, including the U1R round
refusal (8) and the two U1T outer-hex proof refusals (35, 42). Check at least
50 admitted rings and their transformed nets. Integrate the removed volume
against the analytical revolution independently of the global solve. Four
named parts exercise R1, R0.5 and R0.25: the deep pocket retains the two
smaller outer-transition refusals; the historical plate retains the R0.25
lower-transition refusal. Keep the angular seams and off-centre control.

For both the through opening and the off-centre blind pocket check R1,
R0.25 and the equal 1 mm bevel with homogeneous rational C0 assembly at
orders 8 and 12. Match the complete oriented square traces and triangular
ends. A Duffy transform changes quadrature weights only. Test affine
reproduction, a deliberately damaged seam, land area, volume, force,
residual, work and energy stability. A pointwise affine check is a diagnostic,
not the proof of compatibility. No test establishes peak stress accuracy,
comparative speed, reliability on unseen parts or superiority over U1R.
