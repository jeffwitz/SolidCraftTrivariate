# Claim protocol · invariance under changes of transverse speed

Base 2dd17636. Does the Cartesian displacement computation on these two
independently extracted cubic nets depend on the interior speed? Use the
original and compatible extraction of the **same direct plan**. Keep the
orthonormal cutting frame and the physical grid fixed. No cached solid,
surface Boolean, fitted IGA correction or deformed vertex layer.

* Development: both [original histories](post-uspline-protocol.md), the
  two circular orientations and 50 transformed diamond pairs (LCG seed
  0x9322d107 as in mixed_sweep, with and without the perimeter round).
  Reserve ten new diamond pairs using seed 0x5ca1ab1e, the same LCG,
  scale 1+i%3, rotation on even i, shift 29-7i for i=0..9. Commit code
  before using these. Keep failures. Budget 4096 working cells.
* Use unit-leaf powers through degree four per coordinate. Split swept
  intervals at all physical knot crossings, integrate transverse intervals
  by primitives and use the analytic miter section for the native round.
  Compare each net independently with the rational plus pi integral
  of the original unsplit construction, and the diamond volume formula
  with the analytic round loss. Exercise analytic box moments separately.
  Relative total volume error <=1e-10. No negative volume or overshoot
  beyond 1e-10 of a leaf. Maximum absolute difference of any moment
  between nets <=1e-10 leaf volumes. No redistribution or normalization.
* Use nine intervals on the longest dimension (nearest integer on other
  axes, minimum three). Verify moments on this grid and one local THB
  split by two on all axes of the central half of the sweep (cell centres
  in [1/4,3/4]). Compare the original histories and the first reserved
  rounded diamond mechanically on both grids. Use the crossed job
  (fixed bottom, -1 MPa on the horizontal top only), physical Q2 C1
  THB assembler, threshold 0.001. Independent support selection, same
  coefficients sites, equal free counts, equal area and volume to 1e-10,
  relative projected residual and force imbalance <1e-8, relative
  differences <=1e-8 for strain energy, coefficients and physical stress
  tensor in aggregate Euclidean norm at common interior probes.
* Expose the change of parameter in a control: ordinary unsplit
  parametric Gauss q6 per working element (collapsed tensor for a
  prism) binned on the initial physical grid for the two original
  histories. Report discrepancies without a gate on this diagnostic.
  This is not the production panel schedule. Integrate with full-cell
  shortcuts disabled as a cross-check on the original histories.
  No speed, peak accuracy, FEM equivalence or error-estimator claim.
