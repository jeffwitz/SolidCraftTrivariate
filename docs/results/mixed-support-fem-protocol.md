# Do independent component coefficients improve the two-cut stresses?

Freeze on 570af780 before any pointwise comparison of the new fields.
One known rounded case. Its energies and exploratory mid-plane pictures
are known, as are the historical FEM and THB results. This is a fixed
comparison, with no tuning and no inference about new solids.

## Inputs and solves

Use the [original feature and mechanical job](crossed-localization-protocol.md)
from crossed-localization/inputs.zip. Rebuild the experimental direct
construction from the operations without the cached body. Require identical
partial and strip integration streams. Keep the 2 mm round, complete base
clamp, −1 MPa on the horizontal end only, 70000 MPa and Poisson ratio
0.33. This is the same design with potentially different profile fits and
FEM boundary approximation. Check volume and loaded area within 0.1% of P5.
Compare only physical stations in material. Do not equate exact strip
reconstruction with exact correspondence of the two domains.

* Use the original n=9 uniform and central THB grids from the
  [component experiment](mixed-separated-field.md). Also run the same
  grid pair at n=15 as a fixed resolution check. For each, change only
  the component option, including its associated extension and clamp
  treatment. Keep section integration, order 23 and divider cancellation.
  Record all refusals. Use serial processes, SuperLU, single-thread
  BLAS. Report free displacement DOFs, leaf counts, split counts, energy,
  relative residual, imbalance and wall seconds from grid preparation
  through equilibrium. Record native rebuild and sampling separately.
* For context re-evaluate the [published depth-five THB](physical-thb.md)
  from its gzip file. Its different grid, atlas and quadrature make it
  a control, outside the paired comparison. Retain the published times.
  No timing, equal-cost, convergence-rate or solver superiority claim.
* Reuse the independent P2 FEM with local cubic enrichment P3, P4 and P5.
  Check the frozen mesh, reference metadata and profile digests in
  crossed-localization/run.sha256 and physical-thb/fem.sha256. Recompute
  the two successive convergence tests of the original protocol. P5 has
  995340 free DOFs. Re-evaluate the full tensor on all four profiles
  from L5.msh and the saved P5 solution, requiring relative von Mises
  agreement with the archived values below 1e-9 and inversion error
  below 1e-6 mm. Use the original FEM timing, without a new solve.

## Observables and decision

The primary comparison is the original local THB band at n=9. Freeze
all 2224 points per trace on both offsets and both sections. Inspect
Y = −19.4705 mm first. Reserve Y = −14 mm as the transfer check, releasing
both only after the comparison program is committed. Both planes were
studied previously. Neither is an unseen part. Do not refit after release.

Use direct displacement gradients, no recovery, smoothing or coordinate
shifts. Report relative discrete L² von Mises error and tensor Frobenius
error, normalized by the P5 norm on each line. Report the two tip maxima,
global profile maximum, absolute relative peak discrepancy and distance
between winning stations. Use the existing X = 10 mm lobe split. Require
all line points in the mixed domain. For each 0.05 mm inspection raster,
compare all common material samples, counting excluded points and any lost
FEM maximum. Use a single scale across maps. The raster does not certify
the maximum on the wall.

1. Call separation an improvement of the primary traces only if both
   the von Mises and tensor errors decrease strictly on **both** 0.5 mm
   lines. Report each grid independently. Do not substitute energy for
   this decision.
2. Separately test the prior [stress gates](physical-thb-protocol.md).
   Each 0.5 mm line requires ≤5% von Mises L², ≤5% peak discrepancy,
   same tip and ≤0.75 mm separation. At 1 mm require both 5% limits.
   Report the location, including the unresolved FEM movement on the
   first section. Require ≤1% energy discrepancy, residual and force
   imbalance below 1e-8. Report the raster checks (≤10% peak discrepancy,
   ≤0.75 mm motion, FEM maximum retained) separately. This does not
   repeat the prior quadrature or depth studies. Retain every failed test.
