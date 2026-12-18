# Physical C¹ across a turn, its bottom and a protected fillet collar

Capability · local analysis copy only. [Selection and certification](../../scripts/experiments/mixed_c1/star_geometry.py) · [space and outgoing traces](../../scripts/experiments/mixed_c1/star.py) · [tests](../../scripts/experiments/mixed_c1/test_star.py).

![Two compact functions on the same axial section](figures/turn-star.png)

Orange: crossed attachment. White dot: contact rail. Each plot shows one
scalar mode normalized on the section, **not** a stress or a loaded body.

## Input and material coverage

Start with an audited complex and its conforming working cells (parent,
domain, rails). Among [ruled turns](c1-turn-cavity.md) take the highest
ranked candidate; refuse if its neighborhood does not qualify. No saved
field, name, size or family audit is used to select the patch. Use declared
face incidence, including reversed second coordinate at the bottom. Require
two half-depth layers in the core and collar, one underlying cell per side,
no extra internal contacts and the two declared upper rails. Check that the
unmasked surfaces are exposed. A different layout needs another construction.

Sampled domains only select cuts uniquely recoverable from exact clamped
full Bézier spans, interface endpoints or bisection. Each cell lies in one
span. Restrict integer homogeneous controls over QQ in the original turn's
orthogonal normalized physical frame. No rounding to fit a patch; no new
approximation of the quantized input. Require all identities below on whole
polynomials. Write u,v,w for parameters, x,y,z for physical coordinates,
X,Y for the two old section coordinates on either side.

* Core: verify `(X,Y,(w+layer)/2)` then apply the certified oblique shift
  `g=x−αy` in both layers. The original turn proof gives exactly the same
  material with positive determinant. No neighbor is reparameterized.
* Bottom: `(X(u),Y(u,1−w),(v−1)d(u))`. Require positive Bernstein controls
  of d and matching depth at the old split. Strict X monotonicity and the
  ruled wall give positive orientation and full coverage below z=0.
* Lower collar: `(L(u,v,w),1+h v,w/2)`, h>0. Positive Bernstein controls
  of Lᵤ, fixed outer x endpoints and a shared (possibly curved) separator
  give a nonoverlapping rectangle at each depth. Check L=X on v=0 and w=1.
* Upper collar: `(X(u),A(v,w)/W(w),B(v,w)/W(w))`, W strictly positive.
  The bottom agrees with the lower layer, v=0 gives `(1,(1+w)/2)` and
  the top has z=1. Require Aᵥ>0, `C=B_w W−B W'` nonnegative and not
  identically zero at v=1. Thus the outside arc rises strictly and the
  boundary is simple. In the normalized frame the determinant is

      X' [Aᵥ C − Bᵥ (A_w W−A W')] / W³.

  Require all tensor Bernstein coefficients of the bracket positive
  except the last (v=w=1), which must vanish. This proves positivity off
  the rail, and order one in `(1−v)+(1−w)` near it by the two positive
  adjacent coefficients. Interior orientation and boundary degree one
  establish section injectivity and coverage. Keep the singular labels.

These regions have disjoint interiors. The bottom and collar touch on a
line. The two central attachments meet the old split at x=0, whereas the
new split ends at x=αy on the bottom and x=α on the collar. Since 0<α<1,
left/left, left/right, right/right are precisely the positive-area overlaps
for each attachment. There are 18 internal contact regions after the shift,
not 18 distinct interface planes. No duplicate integration or internal load.

## Field and admissibility

Signed, fitted, physical polynomial modes, **not** a global U-spline basis.
For each column and each planar contact f=0, require the difference to be
divisible by f². On the curved lower split require the same polynomial.
This identifies values and gradients including at incident edges. Identical
parameter derivatives are neither assumed nor required. Use:

* common physical P4 (35 columns, includes P2);
* z² on the bottom, (1−y)² on the collar, `g² z² (1−y)²` on the right
  core only (each zero elsewhere);
* with `M=((x−left)(1−x)y)²`, two compact pairs:
  `M(1−y)² {1,z}` on core and bottom, `Mz² {1,y−1}` on core and collar,
  extended by zero elsewhere. They transmit value and slope respectively.

`trace_operator` maps columns to monomial coefficients of the value and
the derivative in the **positive normalized** coordinate on each cut, not
an outward unit normal derivative. Row labels include the source cell and
parameter face. Only 17 possible external cuts: both outer axial ends,
y=0 on right bottom/core, y=1 on the bottom, z=0 below the collar. These
are treated as cuts even on isolated generated examples. All four compact
columns vanish there to second order. The exact trace rank test gives 38
independent outgoing columns; the four remaining ones are independent
by restriction to bottom and collar separately. They do not make the other
38 compatible with a frozen exterior. A full insertion needs exterior
first-jet matching in a common frame and rebuilt incidences.

Physical derivatives are evaluated before pullback using only the constant
frame inverse. They extend continuously to the rails. With a homogeneous
linear elastic material every stiffness integrand is bounded by a constant
times the map determinant, including at the simple zeros. The pullbacks
have no denominator zeros on the closed cubes; tensor Gauss quadrature
converges for these integrands (and the polynomial manufactured loads on
each region). Surface tractions use oriented area vectors. This argument
applies to this space, not arbitrary fields on the singular cells. It does
not bound approximation errors under service loads.

## Reproduction

Use the dependencies and audited retiled-hybrid output `W` from the
[turn replay](c1-turn-cavity.md). `feature.json`, `auto.json` and `job.json`
are hash checked. No q6/q8 displacement archive is required.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=$PWD/scripts/experiments:$PWD/scripts
D=scripts/experiments/mixed_c1
/usr/bin/python3 -s "$D/test_star.py" -v
/usr/bin/python3 -s "$D/test_turn.py" -v
/usr/bin/python3 -s "$D/replay_star.py" "$W"
MPLBACKEND=Agg /usr/bin/python3 -s "$D/draw_star.py" "$W" docs/capabilities/figures/turn-star.png
```

Fifty seeded neighborhoods with varied depths, wall profiles, collar
sections, gauges, split warps, cell orders and link directions plus their
translated, cyclically rotated, twice-scaled copies. Refuse missing or
additional rails, incorrect vanishing order, broken restrictions, gauges,
orientations, C⁰-only joins and noncompact extensions without writing input.
Use the dense Neumann patch solver with six rigid modes projected out:
unit traction stress, pure linear bending stress, and manufactured axial
extrusion displacement `M[(1−y)₊² + z₊²]`. Derive body forces and tractions
from independent analytic derivatives, not from discrete stiffness. Check
full equilibrium, stresses on separate volume and rail samples, both
traces on all 18 contacts (independent cubic inversion), energy scaling and
independent volume and bending moments from the **original** sections and
outer collar arc. Numerical test guards 1e−8; they are not CAD tolerances.
Generated solves: q16 binary64. Named crossing and transformed copy: q16
and q20 with extended accumulation and energy sensitivity check. The
patch includes artificial cut loads, **not the original whole-part load**.
No claim on stress concentrations, THB convergence or superiority to FEM.
