# Stress comparison after preserving constant sweep coordinates

[Original study and refusal](mixed-support-fem.md) · [Replay protocol e8e01966](mixed-plane-replay-protocol.md) · [Full data](mixed-plane-replay/metrics.json)

**Follow-up.** The [matched depth-five comparison](mixed-matched-five.md)
now holds the THB space fixed and solves on both atlases. The earlier
experiments below retain their original grids and outcomes.

**The fine split solve now completes. Its stress field still fails the
acceptance criteria.** On the first section it selects the wrong end of
the opening. The extra coefficients correct one form of artificial
coupling, while a coarse approximation can still miss a concentration.

## Which geometry was used?

**Depth 5 uses the earlier native atlas.** The driver reads the
[archived solution](physical-thb.md) on 622 certified charts and evaluates
it at the common stations. Its 65,970 coefficients counted here are free
displacement components. The five refinements belong to the immersed
mechanical field.

**All eight new runs use the mixed atlas.** The [local strip route](mixed-local-strips.md)
restores the same integration sections as the direct partial construction.
The two meshes per base resolution are uniform and once refined in a
central band. Shared and split refer to independent coefficients across
voids. All use immersed physical C¹ Q2 displacements. The tetrahedral FEM
is a separate reference.

The [standalone compatible spline net](mixed-compatible-lines.md) was
tested separately as geometry. None of these stress fields uses that net
as a displacement basis. Neither a global U-spline on the partial atlas
nor the mixed atlas with the earlier five-level refinement is tested here.
The difference in errors cannot be attributed to geometry alone.

## Why the fine solve stopped

On the refined grid the end of the cut lies on a knot plane. A constant
Bernstein ordinate of 15 in grid units varied by as much as 5.33e−15
when evaluated as a weighted sum. This deposited positive mass in 21
leaves that the exact connectivity graph identified as empty. Both
integration partitions exhibited the problem. The [repair](../capabilities/mixed-physical.md)
at cb6f29d0 tests equality of all four rational ordinates and directly
uses one converted coordinate when they agree. No leaf-volume threshold
is needed. The topology check remains in force. The new regression
checks 60 translated and scaled box pairs with the gap on either
transverse axis, a positive strip only 2⁻³² of a cell wide and a curved
rail whose endpoints agree.

## Same runs after the repair

The calculation still uses the immersed physical field on the mixed sweep.
Here local means one fixed central split. Each pair of errors gives the
first and second Y sections at 0.5 mm inside the wall. Time covers grid
preparation through equilibrium. The two controls retain their original
calculation times. Different solvers and different fields preclude a
speed ranking.

| Integration domain and grid | Coefficients | Free displacement DOFs | Seconds | Energy gap (%) | von Mises L² (%) | Tensor L² (%) |
|---|---|---:|---:|---:|---:|---:|
| Mixed atlas · uniform 9 | Shared | 1,617 | 0.47 | −40.92 | 66.78 / 68.50 | 126.11 / 131.53 |
| Mixed atlas · uniform 9 | Split | 1,683 | 1.46 | −26.99 | 70.45 / 72.33 | 113.49 / 115.28 |
| Mixed atlas · local 9 | Shared | 4,914 | 2.23 | −21.37 | 70.27 / 71.83 | 120.30 / 122.33 |
| Mixed atlas · local 9 | Split | 5,073 | 3.30 | −18.25 | 58.23 / 58.49 | 101.12 / 101.83 |
| Mixed atlas · uniform 15 | Shared | 5,610 | 2.48 | −33.36 | 79.10 / 81.61 | 152.25 / 160.28 |
| Mixed atlas · uniform 15 | Split | 5,772 | 3.44 | −16.13 | 61.01 / 61.80 | 105.61 / 107.17 |
| Mixed atlas · local 15 | Shared | 16,746 | 24.34 | −18.57 | 68.18 / 68.09 | 112.05 / 113.99 |
| Mixed atlas · local 15 | Split | 16,806 | 19.49 | −12.52 | 55.09 / 55.11 | 94.41 / 94.41 |
| Earlier atlas · THB depth 5 | Shared | 65,970 | 288.39 | −0.61 | 0.50 / 0.59 | 1.42 / 1.11 |
| FEM P5 | Reference | 995,340 | 105.78 | — | — | — |

The previously completed von Mises samples changed by less than
3.3e−13 MPa on the profiles and rasters. All calculations completed.
Three of the four paired tests show lower errors in both norms on both
primary lines. Uniform 9 still fails that test. All eight mixed fields
fail the stress, raster and energy criteria. Equilibrium passes throughout.

The local 15 split used 4,452 fragments in 4,445 occupied leaves out of
5,184. Seven leaves required multiple fragment integrations. The 154
split scalar columns increase the free vector count by only 60 after
extension and constraints. The energy is 1.657166 N mm, residual
3.38e−14, force imbalance 3.36e−13. At 0.5 mm the peaks are 5.837 and
5.982 MPa, displaced by 40.58 and 1.68 mm. At 1 mm the profile errors
are 49.96% and 49.61%. The reference location at 1 mm on the first
plane remains unresolved.

![Two physical sections with the FEM and three THB fields](../rtd/_static/atlas/mixed-stress.png)

The crosses mark maxima on the 0.05 mm inspection rasters. The raster
includes material closer to the wall than the profiles. Two FEM samples
are excluded from each mixed comparison. Both FEM peaks survive. These
are sampled maxima, with no assertion about the limit at a sharp edge.

## Diagnostic after measurement

![Grids and locations on the first section](../rtd/_static/atlas/mixed-resolution.png)

The first FEM profile peaks at X = 32.0275 mm. The n = 15 central band
spans only −14.0333 to 23.5333 mm. At that peak the cell is still
5.37 × 5.56 mm in X and Z. On the second section the maximum at
X = −9.7106 mm lies in a 2.68 × 2.78 mm cell. The published depth-five
field has a transverse pitch near 0.12 mm at both stations. Its atlas,
quadrature and extension also differ. This observation motivates testing
refinement driven by geometry or equilibrium on the mixed field.
No refinement was chosen from these FEM locations.

## Reproduction

Run the [same commands](mixed-support-fem.md#independent-reference-and-replay)
at e8e01966 with a **fresh output directory**, keeping the original run.
The replay used the original tensor.npz and the original FEM archive.
Compare the two sets of generated field files by taking the maximum
absolute difference of the finite entries of vm and maps for each
previously completed field. Generate the diagnostic figures from this
revision after the solves.

```bash
python3 tests/references/plot_mixed_resolution.py "$FEM" "$OUT"
```
