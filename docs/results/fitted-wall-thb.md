# Fitted wall THB on the complete bevelled crossing

[Protocol](fitted-wall-thb-protocol.md) · [Construction and commands](../../scripts/experiments/fitted_wall_thb/README.md) · [Metrics](fitted-wall-thb/metrics.json) · [Raw stresses](fitted-wall-thb/stresses.npz) · [Selected pairs](fitted-wall-thb/mark.json) · [Stop note](../blockers/2026-12-19-fitted-wall-thb.md)

**Fail on energy and all four profiles at every stage and both orders.**
The high-order sequence increases half-work monotonically but closes only
0.634% of the original gap to the FEM reference. At 70968 free components,
7.6% more than the archived immersed THB, error remains 19.706% vs 0.607%.
On B at 0.5 mm the dominant end changes to the correct one but the final
location misses the 0.75 mm limit. This tests one construction, not a limit
of fitted approximation or THB.

## What changed

Claim on `ac8e9af4`, frozen at `c6968ff5` after geometric counts but before
mechanical measurement. Same known [CAD, STEP FEM and immersed controls](opening-bevel-fit.md)
and [global fitted base](full-jet-crossing.md): two crossing spline cuts,
40 mm blind depth, R2 outside, 0.25 mm front opening bevel. Same 105-parent
analysis copy, 990 native cells, base clamp, −1 MPa on the horizontal top,
E=70000 MPa, ν=.33. No CAD or geometry partition change. Fresh solutions
at all stages including the base. Archived FEM P5 and immersed control
not re-solved. Reference scores already known; no line, tensor or archived
solution used for selection or assembly. Single known load, no inference
on other parts, bevel lip, continuous maxima or timing.

* Pilot: original frame and curvature selection, count 21, five masks
  (98, 215, 86, 99, 98 marked parent cells), verified identical by index
  after scoring. All concave markers of the selected sweep in the first
  two levels; `curvature * min(h) > 0.12` later, radius 2.4 in local
  grid units. **Only the first two refinements are solved** on the fitted
  section, selected by unknown count, not error. There is no cut-cell
  support filter. Same physical marks do not imply the same active space.
* Add a native 4×4 Q2 section seed, then dyadically subdivide by projected
  panel centres with marked ancestry. Truncation applies to this additional
  hierarchy, not the signed base. Hermite lifts transmit value and physical
  axial slope across 90 joins on 160 regular cells, of which 20 belong to
  two pairs. New first jets vanish on the two strip ends and the transverse
  side opposite the free wall, and at far axial ends. The lift spans neither
  arbitrary adjoining strips nor all marked material. The base still acts
  throughout. No background displacement grid or post-solve smoothing.
* The same 890 regular, 96 protected edge and four sector cases remain.
  No new field uses an inverse Jacobian at a protected singularity. For the
  additional terms regular closed cells, finite Q2 pieces and bounded
  Hermite factors give integrable stiffness. Volume determinants were
  positive at quadrature points; sampling alone is not a map certificate.
* On a separate curved strip `(u,v+u²)` with analytic target
  `sin²(πu) v² exp(v)` the relative H¹ projection check decreased from
  7.151% through 1.983% to 1.329%. This is a section test, not an elastic
  convergence rate. Section rank, nesting, protected boundary coefficients,
  explicit two-sided internal seam checks, variable-thickness gradient and
  refusal tests passed. 707 retained section columns truncated across both
  steps combined. The direct sum and transfer arguments are in the replay.

![Where correction jets stop, selected strips only](fitted-wall-thb/section.png)

## Full load

Bulk Gauss 10/14, enriched leaf Gauss 6/8, end rule 16. The same finest
form is restricted to each nested space within an order. The table uses
high order; the two orders give the same numbers at displayed precision
for the fitted energy and profile errors. Errors below are relative to P5.

| Field | Free | Half-work N mm | Error % | VM L² % A/B 0.5 mm | A/B 1 mm | B 0.5 motion mm |
|---|---:|---:|---:|---:|---:|---:|
| Fitted base | 26112 | 1.518769 | 19.832 | 45.875 / 34.329 | 39.566 / 26.852 | 41.471, wrong end |
| + wall seed | 30432 | 1.519661 | 19.785 | 45.743 / 34.058 | 39.583 / 26.683 | 0.689 |
| + L1 | 42984 | 1.520571 | 19.737 | 45.687 / 33.908 | 39.324 / 26.819 | 0.642 |
| + L2 | 70968 | 1.521150 | 19.706 | 45.725 / 33.797 | 39.049 / 26.723 | 0.967 |
| Immersed q8 | 65970 | 1.882978 | 0.607 | 0.474 / 0.584 | 0.487 / 0.663 | 0.052 |
| FEM P5 | 999087 | 1.894484 | — | — | — | — |

![Comparison and raw profiles](fitted-wall-thb/comparison.png)

At L2 q8 the measured peaks A/B at 0.5 mm are 4.348/5.385 MPa vs P5
6.599/6.475, errors 34.12/16.84%; motion 0.450/0.967 mm. The A 1 mm
position remains reserved (dominant end reversed). Independent principal
stress readback confirms all 32 profile failures. The four order-sensitivity
checks pass; L2 relative changes are 6.42e−11 in energy and at most
6.69e−10 in VM profiles. Stable integration does not validate accuracy.

Across eight solves: maximum free residual 5.83e−12 and imbalance 1.42e−12.
All six half-work gains match half the squared stiffness norm of the
increment within 1.28e−12 of final stage energy. At L2 q8, volume
166926.194296 mm³, area 3066.947842 mm². All native contact tests pass:
4×4 samples on each of 2190 fragments give maxima 6.89e−12 MPa tensor,
3.41e−12 MPa traction, 2.28e−18 mm displacement and 4.55e−14 mm position
at L2 q8. These are sample maxima, not global bounds.

## Why marking alone was not enough

[Exploratory post-score readback](fitted-wall-thb/coverage.txt): 68 of the
76 probe-bearing charts are enriched, including 2105 of 2224 stations on
each primary line. **Neither P5 primary peak station is in an enriched
chart**, even though both belong to all five physical masks. Both v sides
are internal in the corresponding end charts; the free-wall pair criterion
excludes them. At the exact P5 stations the L2 stresses are 2.496/3.145 MPa
vs immersed 6.563/6.448. Removing the direct extra coefficients while
keeping the fitted base coefficients of the L2 solution changes neither
value. Changes there come indirectly from the coupled solve. This shows a
coverage defect, not that correcting it would close the global energy gap.
