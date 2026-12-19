# Do fitted section functions still help at the same local budget?

**Yes for the two near-wall profiles on native U, not for every peak.**
At 88,307 free unknowns, with the same summed enrichment over the same
physical bands, offset functions reduce the q9 relative von Mises line
errors by 21.2% and 24.7% relative to the tested Cartesian control at 0.5 mm.
The two reaction magnitudes differ by only 0.023 N out of a roughly 43.5 N
discrepancy to FEM. Neither enrichment explains that plateau.

[Protocol](cartesian-band-control-protocol.md) frozen at `34ba9cb1` on
`ee959e6a` · [Replay](../../scripts/experiments/cartesian_band_control/README.md)
· [All six scores and gate flags](cartesian-band-control/comparison.json)
· [Additional tensors](cartesian-band-control/cartesian.npz)
· [Original tensors](native-offset-thb/stresses.npz).

![Guide lines, Cartesian centres and q9 line errors](cartesian-band-control/matched.png)

Green lines: guide knots in physical XZ. Orange points: retained Cartesian
centres, not interpolation nodes. Only the two enriched spaces have the same
budget. The guide edge in the figure is not the native cut trace.

## What was held fixed

The [native crossing](native-offset-thb.md) has two intersecting spline
subtractions, an entrance bevel and an outer round. Use its saved q6/q9 K
and platen masks, unchanged Q2 THB, screened free rows, bottom clamp,
838 prescribed normal coefficients (−0.001235415760227482 mm), free top
tangents, same linear elasticity and scaled SPD direct solver. Reuse its
bare and fitted scores without recomputing their fields. Only two new
solves. The [matched FEM](dirichlet-crossing.md) is independent, on the STEP
mesh, not the native integration geometry or an exact continuum solution.
The four known lines (8,896 stations) were held out of the new construction
and solves. No blind part, no change to physical boundaries or CAD contracts.

### Construction and why it is matched

* On each half of a band let W be the sum of the 60 active fitted section
  functions. The central seam and artificial ends have zero value and first
  jet. The native wall is a cut, **not** a zero edge. Use the same clipped
  chart, Jacobian, depth interval and six or thirteen cubic depth functions
  as for the original fitted correction. Both stop short of the entrance;
  neither directly enriches the fillet, bevel or intersection.
* Set an isotropic XZ spacing from half-section area per unknown. Left:
  0.75449, 0.96821 mm; right: 1.57536, 1.10404 mm. Integrate the mass of each
  cardinal tensor cubic over the guide half, keep the 60 largest and group
  the rest with their nearest retained centre. Moving a small cut support
  into a neighbouring coefficient, rather than deleting it, keeps a partition
  of unity. Mass here means integral of the basis, not squared norm.
* For each group sum its cardinal cubics to get P. Use **W P** and gradient
  **P grad W + W grad P**. Since the groups sum to one, summing all new
  functions gives exactly W, including its derivatives. This rules out a
  larger overall support or extra functions as the only explanation. It
  does **not** match individual supports, local resolution or effective
  polynomial degree. The window is itself chart-based. This is not a pure
  chart-free refinement of Cartesian THB, nor isolation of orientation from
  aggregation, spacing, anisotropy and the product window.
* Each band therefore adds 120 × 6 or 120 × 13 scalar functions, 6,840 free
  displacement coefficients total. No drop or retry. At both orders summed
  value/gradient discrepancies ≤1.78e−15 at integration points. Smallest
  eigenvalues of diagonally normalized section mass ≥0.01190 and ≥0.01466.
  These check the sections, not a condition bound on the entire operator.
  Native clipping and the fitted quadrature are shared; no additional split
  at Cartesian knot lines. Order sensitivity is a check, not an error bound.

## Frozen readout

Percent errors are relative discrete L2 norms over all unsmoothed stations
on each line. Reaction is magnitude in N against FEM 4,490.425627 N.

| q | Enrichment | Free | Reaction | Error % | A 0.5 | A 1 | B 0.5 | B 1 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 6 | none | 81467 | 4534.02284 | 0.97089 | 1.27311 | 1.16958 | 1.21530 | 1.21427 |
| 6 | Cartesian | 88307 | 4533.97457 | 0.96982 | 1.09605 | 0.94968 | 1.04003 | 0.92093 |
| 6 | offset | 88307 | 4533.95188 | 0.96931 | 0.86379 | 0.90813 | 0.78399 | 0.86160 |
| 9 | none | 81467 | 4534.01324 | 0.97068 | 1.27297 | 1.16962 | 1.21511 | 1.21420 |
| 9 | Cartesian | 88307 | 4533.96496 | 0.96960 | 1.09594 | 0.94972 | 1.03998 | 0.92079 |
| 9 | offset | 88307 | 4533.94229 | 0.96910 | 0.86359 | 0.90853 | 0.78347 | 0.86176 |

Relative to bare at q9, Cartesian reduces A/B half-mm errors by 13.9/14.4%,
offset by 32.2/35.5%. At 1 mm the incremental reduction vs Cartesian is
only 4.3/6.4%. Both enriched arms qualify. Offset wins the four primary
comparisons and the joint gate (no worse reaction at either order); the latter
is an ordering, **not** evidence of a practically meaningful stiffness gain.

| q | Enrichment | Tensor errors %, A0.5 / A1 / B0.5 / B1 | Peak amplitude errors %, same order |
|---|---|---|---|
| 6 | none | 2.5174 / 2.4026 / 2.4582 / 2.3012 | 0.9338 / 1.0675 / 0.4571 / 0.5837 |
| 6 | Cartesian | 2.1520 / 1.8636 / 2.0770 / 1.7695 | 0.4694 / 0.8145 / 0.0081 / 0.2985 |
| 6 | offset | 1.6037 / 1.6703 / 1.5090 / 1.5687 | 0.4419 / 1.1471 / 0.0339 / 0.6644 |
| 9 | none | 2.5173 / 2.4026 / 2.4581 / 2.3011 | 0.9333 / 1.0673 / 0.4563 / 0.5835 |
| 9 | Cartesian | 2.1527 / 1.8634 / 2.0774 / 1.7693 | 0.4675 / 0.8184 / 0.0101 / 0.3000 |
| 9 | offset | 1.6035 / 1.6708 / 1.5086 / 1.5690 | 0.4414 / 1.1460 / 0.0351 / 0.6655 |

**Peak counterpoint.** All select the correct end. At both orders the bare
space hits all four sampled FEM argmax stations. At 0.5 mm both FEM maxima
are at XZ (−9.89139, 31.62842) mm on A/B (Y −19.4705/−14 mm). Offset misses
by 0.05045 mm and Cartesian by 0.10122 mm. At 1 mm both enrichments hit A
and miss B by 0.06320 mm. Cartesian peak amplitude is closer on three of
four lines. Do not equate profile accuracy with finding a singular maximum.

**Checks.** Cartesian energy sensitivity 2.12e−6 relative and worst VM
profile sensitivity 1.54e−5 or less. Across both orders residual <9e−16,
base imbalance <5.1e−11, trace error zero. Sampled jumps across the same
25,596 and 50,040 chart stations per order: displacement <1.3e−19 mm,
stress and traction <2.8e−14 MPa. Simple cardinal knots are C2; these
samples check the chart joins, not every Cartesian knot intersection.
See JSON for coordinates, individual gates and observational timings.

This controls the **number and region** objection for one competitor only.
It does not settle equal total time, other lattices, other parts, FEM error
or material interfaces. Next diagnostic: localize common unresolved work
before changing strong boundary conditions. Do not change solver defaults.
