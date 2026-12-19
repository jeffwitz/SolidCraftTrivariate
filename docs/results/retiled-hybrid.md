# Complete bevelled crossing: reconnected NURBS and MLS with fitted interior modes

[Protocol](retiled-hybrid-protocol.md) · [Scripts and replay](../../scripts/experiments/retiled_hybrid/README.md) · [Source and independent FEM](opening-bevel-fit.md) · [Pair reconstruction](../capabilities/retile-sweep-interfaces.md)

## Design and scope

Freeze `f190901f` on `fadd41b9`, comparator `13f64cf9`. Same known
`Ouverture-chanfrein-025.sc` (`5d015001…`) with the two spline cuts, outside
R2, and lateral opening bevel 0.25 × 0.25 mm. Same 70000 MPa isotropic body,
Poisson ratio .33, base clamp, 1 MPa on the horizontal top. Independent
STEP-based NGSolve P5, 999087 free components, half-work 1.894483679 N mm.
Reuse the archived geometry sites, not solutions. P5 energy and previous
scores already known. The four lines are excluded from construction,
assembly and solver settings. The fitted arm was scored while the other
arm was running. No blind claim about other shapes or loads. Raw stress,
no smoothing. A at 1 mm is not position gated. No profile on the bevel lip.

## Geometry and fitted extraction

Ten disjoint pair fusions move only interior controls; the exterior nets of
each cavity and design identities are preserved under the retiling contract.
Analysis copy only. Certified-domain readback gives 990 boxes, each matched
bijectively to the source by the half-interval injections. Transfer rail
metadata, not displacement. Protected nonregular spans: 96 rail cases and
4 sector cases. No new proof of global injectivity or stiffness integrability.

[Extraction check](retiled-hybrid/extraction.json): 2190 paired faces;
maximum sampled geometry gap 4.55e-14 mm. Matched rational field, minimum
degree two, with compatibility on singular rails. 188 nontrivial value
matches, 710 selected derivative joins. Affine coefficient defect 2.53e-10
in centered, normalized modes. For the physical test (-xz,0,x²/2), the
worst pointwise Euclidean interpolation defect over the local 4³ rules
is 2.05777 mm² before multiplying by curvature. This is nodal interpolation
on individual cells, not a best approximation or a global bending solve.

The 105-parent rational field still fails. At q8 the largest sampled jump
is 20394 MPa between `band/sweep/53` and `band/sweep/61`, outside the moved
sheets. At q6 it is 25394 MPa. Values are numerical discrepancies, not
physical stresses. At that q8 witness the local map condition numbers are
2.35e6 and 3.41. The fixed-face correction in the previous trial is **not**
applied on top of this independent reconstruction. Compare to the original
115-parent q8 rational baseline (10.00% energy error, 39.38/40.69% VM errors,
20303 MPa maximum sampled tensor jump), not to a different CAD revision.

None of the 28 fragments of the ten internalized separators was selected for
matching of first derivatives. Triple knots are not automatically smooth.
[Secondary before/after diagnostic](retiled-hybrid/before.json): at q8 six
of the ten separator maxima fell and four grew. For example `sweep/55` fell
from 4682.49 to 1.288 MPa, `band/sweep/0` rose from 90.07 to 569.12 MPa.
The 4×4 samples are on corresponding patches, **not fixed physical points**
on the moved sheets. These are exploratory diagnostics, not acceptance gates.

## Paired global and local approximation

Reuse the [15973 material sites](retiled-hybrid/sites.npz) and differentiated
[quadratic MLS](material-sites.md) with the distance-to-clamp factor. The
control is a fresh solve on the reconnected atlas, not the previous report.
On each of the 890 regular cells independently use one extra scalar mode

    b(t) = W(1/2,1/2,1/2)/W(t) × ∏ [4 tᵢ (1 − tᵢ)]².

`W` is the denominator of the local map. It is positive; each face has a
double zero. Both the value and the physical gradient vanish there since
the inverse Jacobian exists on the closed regular cell. Extend by zero;
do not enrich the 100 nonregular cells. This is a fitted rational bubble
added to a global meshfree field, **not** an extracted U-spline space.
The bubble cannot alter tractions on a face directly. Changes there can
only come from redistribution of the MLS coefficients. Cross-void support
visibility and rank away from tested points are not established.

The MLS block K, coupling C and independent 3×3 interior blocks D come from
the same quadrature (1054336 and 3558384 volume points; top rule 16).
The RHS is (f,0). Solve the full block system and check the local recovery
β = −D⁻¹Cᵀu, both residual blocks, and the identity that the squared energy
norm of the correction equals the increase in external work. A slower
iterative condensation attempt at q4 was interrupted, not scored. A reporting
error initially summed height-weighted MLS nodal forces; corrected in
`e6d675af` before scoring these fields. Use pressure times integrated area,
check the height moment separately. The translation lift 1 − z/H ties the
resultant check to the free residual, **not** an independent traction integral.
The equations and gates did not change. The two physical fields are checked
at 16 points per face from both maps; agreement of a single MLS field is
not evidence of fitted C1 basis extraction or of pointwise accuracy.

## Results: neither candidate passes

| Field | Order | Free | Half-work (N mm) | Energy error % | A / B VM line error % (0.5 mm) | A peak error % | B motion mm | Tensor jump MPa |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Fitted | 6 | 33996 | 1.7052407 | 9.989 | 39.354 / 40.676 | 6.404 | 0.830 | 25394 |
| Fitted | 8 | 33996 | 1.7052397 | 9.989 | 39.354 / 40.676 | 6.404 | 0.830 | 20394 |
| MLS | 4 | 47919 | 1.8862660 | 0.434 | 2.393 / 2.092 | 5.314 | 0.798 | 1.44e-12 |
| MLS | 6 | 47919 | 1.8860208 | 0.447 | 2.375 / 2.107 | 5.127 | 0.153 | 1.50e-12 |
| Hybrid | 4 | 50589 | 1.8862793 | 0.433 | 2.393 / 2.093 | 5.315 | 0.798 | 1.45e-12 |
| Hybrid | 6 | 50589 | 1.8860315 | 0.446 | 2.374 / 2.107 | 5.127 | 0.153 | 1.57e-12 |

All six pass the algebraic, resultant, volume, area and displacement-gap
checks. All three order pairs pass the prescribed half-work and VM profile
sensitivity gates. Not a convergence proof. Fitted fails all four profiles,
energy and stress/traction jumps. MLS and hybrid fail the A peak at 0.5 mm
at both orders and B position there at q4. All identify both dominant ends.
The archived immersed THB control on the original atlas remains distinct.

![Raw profiles and paired differences](retiled-hybrid/profiles.png)

| Hybrid q6 | VM error % | Full tensor error % | Peak MPa | Peak error % | Sample displacement mm |
|---|---:|---:|---:|---:|---:|
| A 0.5 | 2.374 | 4.712 | 6.937743 | 5.127 | 0.155 |
| B 0.5 | 2.107 | 4.384 | 6.444146 | 0.476 | 0.153 |
| A 1 | 1.815 | 3.687 | 4.988294 | 0.276 | 3.075 (reserved) |
| B 1 | 1.652 | 3.261 | 4.773511 | 0.556 | 0.278 (diagnostic) |

[Secondary decomposition](retiled-hybrid/effects.json), in A0.5, A1, B0.5,
B1 order. At q6 the additional 2670 unknowns increase half-work by only
0.00001072 N mm. None of the four sampled maxima changes index. At A0.5,
VM increases by 4.298 Pa on adding the local part to the re-solved global
field, offsetting a 2.972 Pa decrease from the global coefficient change.
Net +1.326 Pa versus a roughly +338000 Pa discrepancy from P5. These tiny
paired differences are much smaller than quadrature sensitivity; no accuracy
advantage inferred. A 5% gate is not met by rounding. This rules out this
specific correction as a remedy, not other hybrid trial spaces.

[Fit](retiled-hybrid/fit/metrics.json) · [Control](retiled-hybrid/control/metrics.json) · [Hybrid](retiled-hybrid/hybrid/metrics.json) · [Stop and options](../blockers/2026-12-18-retiled-hybrid.md).
Each metrics folder contains raw `stresses.npz` keyed by quadrature order.
Five local, four prior MLS and four benchmark tests passed. Principal-stress
readback confirmed 24 profile decisions. No repository integration run.
