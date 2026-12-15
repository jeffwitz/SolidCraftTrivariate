# Physical completeness at compressed interfaces

Literature review following the [failed crossed study](../blockers/2026-12-15-map-scaled-traces.md).
This is a diagnostic and proposed experiment. No new solve or production
qualification. A normal derivative penalty can lower a jump while losing
local accuracy. A change of coordinates in the same trial space alone
cannot change the exact Galerkin solution.

## A check on the actual native controls

Take the archived feature.json from the [rational trial](../blockers/2026-12-15-crossed-load-residual.md#assembled-rational-trial).
On parents band/sweep/4 and band/sweep/42, restrict to v=0, w=1 and
vary u from 0 to 1. Both end knots are clamped. With w fastest, read
controls 6, 27, 48, 69 (zero based). Each weight is 36000000.
The homogeneous x numerators are

| Parent suffix | Four X coefficients | Third forward difference |
|---|---|---:|
| 4 | -470367216, -470367180, -468789072, -468000000 | -2367108 |
| 42 | 738000000, 740989896, 746969652, 746969688 | -8969580 |

The difference divided by the common weight is the cubic power coefficient
of x(u). It is nonzero in both cases. The pullback of x² therefore has
degree six on these straight edges. The enriched field on the corresponding
cells had degree four along u and constant denominator on those edges.
It cannot reproduce x² there. A missing edge trace excludes exact cell
reproduction by continuity. This does not identify the cause or magnitude
of the measured stress error. The identities above are diagnostic only.
Never use the cell or parent identities in selection.

## What transfers from the literature

* [Engvall and Evans, mesh quality metrics](https://arxiv.org/abs/1810.06975)
  relate Bernstein–Bézier approximation to distortion including higher
  derivatives. A face-to-center inverse thickness ratio omits that information.
* [Collin, Sangalli and Takacs](https://arxiv.org/abs/1509.07619) exhibit
  locking under strong smoothness constraints on planar multi-patch domains.
  [Hasanova and coauthors](https://arxiv.org/abs/2605.13270) analyze planar
  analysis-suitable G1 spaces. Neither result proves locking on our 3D atlas.
* [Luo and Zhu, preprint, Theorem 2.7](https://arxiv.org/pdf/2611.29170)
  separate algebraic physical polynomial reproduction by products from
  Sobolev approximation under extra regularity. Their estimates cannot
  simply be transferred to singular cells. [Babuška and Banerjee](https://arxiv.org/abs/1104.0960)
  motivate subtracting an interpolated part to avoid near dependence.
  Stability must be retested after local selection and trace reduction.
* [Arf, section on multiple patches](https://arxiv.org/pdf/2210.10192)
  uses stress as an independent unknown in 2D and 3D elasticity and reports
  numerical evidence for the multi-patch extension without proving it there.
  Our auxiliary jump variables have no such stress interpretation.
  [Bertrand et al.](https://arxiv.org/abs/1808.02655) equilibrate weakly
  symmetric stresses for stable finite element pairs. [Gantner and Vohralík](https://arxiv.org/abs/2210.08854)
  treat spline fluxes for Poisson. Neither certifies the current local box
  projection or supplies a bound on pointwise von Mises stress.

## A falsifiable next experiment

Before supports, let V contain the four physical affine scalar functions.
Test V + xV + yV + zV. This restricted product proposal follows from
algebra and is not a claim about a published implementation. It contains
all ten scalar polynomials through total degree two. For X=P/W the
quadratic products have denominator W². Merely elevating the numerator
over W generally misses them. The original geometric representation stays
fixed. Multiplying an H¹ field by a bounded physical coordinate with bounded
gradient preserves H¹ on a bounded body. The product rule avoids another
inverse Jacobian for that coordinate. Neither statement guarantees accurate
numerical integration.

Use global, already coupled functions before multiplying by coordinates.
Products inherit scalar trace equality and any physical C¹ matching by the
product rule. Use centered, isotropically scaled coordinates on each support
with the same center on both sides. Test the full space on small problems
first. For a local version select whole supports by the deficit of the six
quadratic modes after projection onto the coupled space. Measure the deficit
in physical gradients using a rotation-invariant symmetric tensor basis.
Retain only independent residual modes and retest after compression.
A local subset does not automatically preserve global completeness.

Use a pure bending field on a box with a compressed interface meeting a
loaded end. With Young's modulus E, Poisson ratio ν and curvature κ, take
u = κ(-xz, νyz, (x² + ν(z²-y²))/2). Then σxx = -Eκz is the only nonzero
stress component and body force vanishes. Superpose uniform uniaxial
compression along z to exercise nonzero constant end traction. Use exact
displacement data on the other faces via a test lifting. A fully clamped
end would change this problem. Compare both regular and compressed
parameterizations, with and without derivative constraints, then repeat
the existing traction and submodel checks on the untouched crossed study.
Keep raw stresses and equilibrated diagnostics separate. No thresholds
changed and no owner decision requested.
