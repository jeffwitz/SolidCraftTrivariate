# Direct sketch CSG: two offset bands under the full load

[Freeze](sketch-offset-crossing-protocol.md) · [Replay](../../scripts/experiments/sketch_offset_crossing/README.md) · [Metrics](sketch-offset-crossing/metrics.json) · [Raw tensors](sketch-offset-crossing/stresses.npz) · [Base reaction](sketch-offset-crossing/clamp.json) · [Remaining failure](../blockers/2026-12-19-sketch-offset-crossing.md)

**The hybrid improves half-work and all four line errors versus the paired
bulk, but fails B peak location at both orders.** The solid is integrated
throughout. This is not a closed fitted U-spline partition: a Cartesian
immersed spline field is indispensable in this experiment. Keep the
archived immersed THB solution for the known benchmark.

Claim, freeze `bc245002` before assembly on `39789273`. One previously
measured case, not blind. The two line positions and previous scores were
known, including the spatial extent of the probe arrays. No probe arrays or
field data in the builder or solver. No tuning after assessment. Compare
with the [independent STEP FEM P5](opening-bevel-fit.md), 999087 free
components, half-work 1.894483679 N mm. Previously published immersed THB
and fitted jets are context only. Different geometries, spaces and costs.

## Domain and field

* Start from section and edits of `5d015001…` and job `e9de39e8…`, not the
  stored cells. Local coordinates X, inward depth Y, height Z. In the main
  slab at each X take the Cartesian product of the remaining Y intervals
  outside the bore and the remaining Z intervals outside the side cut.
  This subtracts the common void only once. The bore lies entirely ahead of
  the blind floor and behind the bevel, clear of the outer round. The back
  slab is solid below the round. In the lip, taper the normal offset to zero
  with depth (513 samples per cubic, shared end normals and interpolating
  cubic, numerical not exact). In the R2 cap inset all four sides by
  R(1−cos θ) at height H−R+R sin θ and subtract the through opening. Load
  only the flat top. No CAD certification, host replay or STEP update.
* Composite station quadrature, cosine substitution at X breaks, split at
  sketch events and grid crossings. Merge floating duplicates within 64
  machine epsilons times station range. Integrate line products exactly up
  to roundoff on spline intervals. q6/q9 volume 166926.146281/166926.145040
  mm³, loaded area 3066.947046/3066.947000 mm² vs STEP FEM 166926.294313
  and 3066.957279. Lip removes 2.795950/2.795946 mm³ vs ideal 2.795946.
  Integral agreement is not a boundary or injectivity certificate.
* Common C1 quadratic tensor field, bottom fixed, top −1 MPa in Z, isotropic
  70000 MPa, ν=0.33. Cut selection by maximum component diagonal. Additive
  cubic turn modes on the two sketch-fitted sections, not duplicate
  material. Both have four active radial rows out of eleven, stop at radial
  parameter 0.5. Zero value and gradient at angular ports, middle sketch
  join and axial ends. Left spans depths 0.25–18.4345703125 mm before the
  bore hull, right 0.25–40 mm in clear material. No enrichment through the
  actual intersection, bevel or fillet. These regions use the bulk alone.
  720 + 1560 added scalar modes. Common vector solve with cross work; 2q
  points per angular and radial span, four per split depth interval. Curved
  section crossings of bulk knots use oversampling, not exact clipping.
  Require positive sampled oriented determinants. Three tests check affine
  work, rigid spin and load, gradients by differences, and coupling by a
  divergence-theorem integral directly on the original cubics.

## Scores

Relative errors in percent. A/B at 0.5 and 1 mm are unsmoothed von Mises
L2 on the same 8896 positions. All 16 new profile decisions rechecked via
principal stresses. The 1 mm locations are not gating; A 1 mm reserved.

| Field | Free | Half-work N mm | Error | A 0.5 | A 1 | B 0.5 | B 1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Bulk q6 | 40485 | 1.880786 | 0.723 | 5.341 | 3.667 | 5.550 | 3.743 |
| Bulk q9 | 40485 | 1.880783 | 0.723 | 5.339 | 3.667 | 5.549 | 3.743 |
| Hybrid q6 | 47325 | 1.886483 | 0.422 | 2.422 | 1.553 | 2.476 | 1.444 |
| Hybrid q9 | 47325 | 1.886482 | 0.422 | 2.424 | 1.549 | 2.475 | 1.440 |
| Archived immersed THB q8 | 65970 | 1.882978 | 0.607 | 0.474 | 0.487 | 0.584 | 0.663 |
| [Archived fitted jets q14](full-jet-crossing.md) | 26112 | 1.518769 | 19.832 | 45.875 | 39.566 | 34.329 | 26.852 |

![Two ends, two lines, raw samples](sketch-offset-crossing/profiles.png)

| q9 | P5 / hybrid peak MPa | Bulk / hybrid peak error % | Bulk / hybrid motion mm | Hybrid verdict |
|---|---:|---:|---:|---|
| A 0.5 | 6.599 / 6.912 | 10.977 / 4.741 | 0.255 / 0.380 | pass |
| A 1 | 4.975 / 5.031 | 2.316 / 1.134 | 0.524 / 2.984 | pass, location reserved |
| B 0.5 | 6.475 / 6.592 | 9.080 / 1.804 | 41.541 / 41.921 | **fail**, wrong end |
| B 1 | 4.800 / 4.755 | 0.741 / 0.946 | 0.421 / 0 | pass, location diagnostic |

At both orders the bulk fails both primary lines and the hybrid fails B.
Peak motion worsens on both primary lines and A 1; B 1 amplitude error
increases. On B 0.5 the separate left/right maxima are 6.479/6.306 (P4),
6.475/6.301 (P5), 6.448/6.288 (THB), 6.413/7.063 (bulk q9), 6.517/6.592
(hybrid q9) MPa. This is a ranking error driven by an excessive right peak,
not disappearance of the left peak. The right local P5 maximum maps to
angular coordinate 0.49865 near the excluded join 0.5, the hybrid maximum
to 0.47373. Proximity does not prove a cause. No inference about continuum
peaks or stress at the lip.

Relative free residuals below 4.6e−14. The metrics include residual forces
on all constrained bulk rows. Excluding dropped small supports, the base
alone balances within 9e−11 relative for all four solutions. Energy changes
below 1.3e−6 relative and VM changes below 4.8e−4 relative. The hybrid
checks 75636 face samples per order on all fitted breaks and zero extensions.
The common C1 bulk cancels at identical physical points. Max position gap
2.01e−14 mm, added displacement gap below 5.7e−19 mm, tensor and traction
jumps below 2.71e−13 and 2.19e−13 MPa. Samples only, not bounds. Small
jumps do not imply correct stress. No comparison at fixed DOF or proof
that offset placement beats other additions of the same size.
