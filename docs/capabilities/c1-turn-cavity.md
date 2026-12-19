# Oblique partition of an extruded spline turn

Capability · opt-in local analysis copy. [Detection and exact construction](../../scripts/experiments/mixed_c1/turn.py) · [physical field and integration](../../scripts/experiments/mixed_c1/turn_elastic.py) · [regression](../../scripts/experiments/mixed_c1/replay_turn.py).
Neither an edit to a host body nor an insertion into the full fitted solver.

![Section before and after the shift and one transmitted field](figures/turn-cavity.png)

Orange: preserved wall and continuation. Cyan: internal separator. The
first panels sample the local Jacobian condition, not mechanical stress.
The third panel shows one scalar function on the cap, not a displacement
solution. The plots are illustrative; the closed-box checks are algebraic.

## Admitted input and choice

`candidates(body, divisions)` consumes a previously audited embedded complex
without embedded edge records. No family test, name, stress, FEM station or
model size is an input to ranking. Consider declared opposed, aligned
axis-zero interfaces, degrees (3,1,1), unit clamped knot vectors with full
interior Bézier multiplicities. One transverse knot rectangle per side,
constant positive weight per adjacent span. The right restriction must be
an oriented affine orthogonal box, including all its elevated controls.
Its origin and three edge vectors define normalized **physical** x,y,z.
The other side must be the exact ruled extrusion below; check all controls.
Input face order can reverse. Unsupported or uncertified pairs are skipped.
Candidates are alternatives, not an instruction to apply overlapping changes.

Let (X(u),Y(u)) be the cubic wall with strictly increasing control x,
nonincreasing control y, starting at (l,h) with 0<h<1, ending at (0,0).
Old cross sections are (X,Y+v(1−Y)) and (u,v). Leave extrusion z unchanged.
For each rational α=i/divisions strictly between 0 and 1, set

    T = (1−u)l + uα
    left  = (X+v(T−X), Y+v(1−Y))
    right = (u+αv(1−u), v).

The shared face is g=x−αy=0. No wall, terminal side or cap image changes.
The upper straight side and the two cap partitions are reparameterized;
neighbor incidence overlays and design lineage must be rebuilt before use.
For each side the boundary is a simple Jordan curve: the wall lies at
x≤0 and decreases to the separator foot, the new cut at x≥0 ends strictly
inside the opposite side. With positive closed Jacobian, boundary degree
one gives injectivity and coverage. The two sides meet only along the cut.
Exact on stored rational controls; no new approximation of the original CAD.

## Regularity certificate

Let a,b,c be squared lengths of the orthogonal edges. Bound the 2D
normalized determinant D by all tensor Bernstein controls at degree (5,1);
require min D>0. Bound the squared physical Frobenius norm S of the
section Jacobian by its maximum Bernstein control at (6,2). For each full
extruded span on the closed unit cube, using the adjugate Frobenius norm,

    κ₂(J)² ≤ (S+c)(c S + ab(max D)²)/(abc(min D)²).

Choose the least worst bound over the supplied budget; require improvement
over the same bound on the original pair. Rank by the squared-bound ratio.
All comparisons use QQ. A smaller upper bound alone need not mean a smaller
actual maximum. On the named regression there is also a lower witness: at
the wall endpoint, ||J||₂ ≥ the old transverse length and ||J⁻¹||₂ ≥ the
reciprocal of the old axial speed (triangular section Jacobian). The
original endpoint axial speed is 3×10⁻⁶ mm against 6.822992 mm transverse;
the new bound is below 41 for the two full-depth spans. This is not a bound
on stiffness conditioning or on maps outside this pair.

## Field construction versus the surrounding complex

These are fitted physical polynomials on two hexahedral charts. They use
the [mixed first-jet rule](mixed-c1-chart.md), not the five-cell template
or a claim of quartic parameter degree. The two new parameter maps are not
required to have identical transverse derivatives. Matching **physical**
first jets requires a difference divisible by g². The coefficients are
signed. All three spaces reproduce common physical P4 and therefore P2.

* `free`: 45 scalar modes. Shared P4 value and P3 transverse slope on g=0,
  plus independent g²P2 on each side. Not all of these are compatible with
  an uncut neighboring patch.
* `bridge`: suppose an outside neighbor supplies a single analytic first
  jet across the new cut on each of z=0 and y=1. The difference of the two
  internal polynomials must also vanish to second order on each of these
  planes (polynomial identity on the extended face). The three distinct
  linear factors are coprime. A nonzero difference requires degree at least
  six: g² z² (1−y)². Add this one-sided mode to common P4. This condition
  removes the split from the two outgoing jets; it does not prescribe them.
* `compact`: for the layout with the wall and z=1 exposed, let
  A=z²(1−y)²(x−l)², B=z²(1−y)²y²(1−x)² and E=A y²(1−x)². Add E and gE
  on both cells and independent g²A on the left and g²B on the right.
  These four modes (up to physical degree eleven) have zero first jets on
  all five attachment planes, so extend by zero there. E transmits value,
  gE a slope; neither is an interior bubble. Only these four extras have
  that extension, **not** the common 35 modes. Other exposure layouts need
  other masks. No result here restores incompatible frozen neighbor data.

## Checks and reproducibility

Use Python 3, SymPy, NumPy with extended long double, mpmath, SciPy and
Matplotlib. From the repository root, `W` is the output directory from
[retiled-hybrid replay](../../scripts/experiments/retiled_hybrid/README.md).
Use the audited `feature.json` and `job.json`; saved matched q6/q8 files
are needed only for the exterior gradient diagnostic. Hashes are checked.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=$PWD/scripts/experiments:$PWD/scripts
D=scripts/experiments/mixed_c1
/usr/bin/python3 -s "$D/test_turn.py" -v
/usr/bin/python3 -s "$D/test_chain.py" -v
/usr/bin/python3 -s "$D/replay_turn.py" "$W" --solve
MPLBACKEND=Agg /usr/bin/python3 -s "$D/draw_turn.py" "$W" docs/capabilities/figures/turn-cavity.png
```

Fifty generated pairs with varied gauges, frames, widths, turns and link
order, plus cyclic rotation, translation and scaling. Symbolic volume and
surface checks, free traction, bending, piecewise quadratic normal displacement,
energy scaling, bad-net and incidence refusals. The archived bevelled crossing
and its transformed copy also exercise bridge and compact fields. The latter
has a manufactured displacement E times the extrusion unit vector, loads
from independent separated derivatives, and nonzero stress on the separator.
The isolated [Neumann solve](mixed-c1-chain.md) uses the original material,
not the original external loads. Verify equilibrium, individual component
errors against analytical tensors on separate volume and face grids, both
traces and order sensitivity with 1e−8 test guards. These are engineering
checks, not a convergence study. Binary64 with a one-sided monomial basis
missed the absolute guard on the stress-free half of the unit-curvature
case; even split modes alone were insufficient. Keep the high-load regression
and unchanged guard. Use extended precision quadrature, accumulation and
residual correction with a double precision projected factorization.

On the named replay, geometry-only selection recovers the old worst pair
on both orders. The four central cells are regular. Saved displacement
traces on the adjacent bottom and fillet strips have incompatible axial
derivatives at the old split. The readback is a numerical diagnostic, not
a certificate. Two adjacent cells have protected rails. Do not insert this
cavity as if its boundary were already compatible. Reconstruct outside
traces with their neighbors, retaining the existing singular classification;
then recheck a whole-body solve under a separate frozen comparison.
