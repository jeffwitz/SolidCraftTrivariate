# Claim freeze: THB and the two offset collars, homogeneous platen

Before measurement on 76a4f51a. No bonded skin. Use exactly case U of
[dirichlet-crossing](dirichlet-crossing-protocol.md), the archived Ubulk and
Uoffset baselines at q6/q9 and its matched independent FEM (989443 free).
Freeze inputs by that revision, including original STEP Uref tensors,
opening-bevel-fit xyz, travel, E, nu, bottom clamp, free tangent, full CSG,
platen and both unmodified cubic Band additions. No pressure or mean-control
oracle. One known part. Hold all four raw lines (8896 points) out of marking
and solving; B is the second readout, not a blind new geometry. No tuning.

* Starting at the archived open Q2 grid, add a midpoint on the first and
  last Z spans and halve the first Y span twice (second split at the lip
  side). These boundary grades are common to all refined runs. In XZ sample
  absolute curvature on 4097 stations per original side cubic. Mark its
  strongest point if at least half the largest curvature. Around each mark
  take the nearest six X and five Z parent spans by parametric cell center
  distance in span units, clipped to the preceding window, halve both axes,
  activate children with entire support inside and truncate the old basis.
  Tensor through depth. Test depths 1, 2, 3. No access to stress or probe
  locations. Level zero remains the archived ungraded control; first change
  includes end grading, subsequent changes isolate THB. This is geometry
  adaptation, not residual estimation or refinement of the cubic spaces.
* At each depth solve both without and with the offsets; no changes to
  traces. Preserve bulk diagonal screen 1e-11, symmetric scaled SPD direct
  solve, same material interval rule q6/q9 split at finest grid events;
  use the same fine overlay in each nested comparison. Integrate additive
  cross terms with >=2q Gauss per original collar span (subdivide to
  resolve fine grid). Check partition, linear precision and affine work.
* Keep all U gates at both orders: residual, base-only and total imbalance,
  work mismatch <1e-8, trace relative <1e-9, energy and reaction errors <=1%,
  each relative station VM norm and maximum amplitude error <=5%, correct
  end within 0.75 mm on both half-mm lines; no 1 mm location gate. Require
  q6/9 energy change <0.2% and each line <2%. Retain sampled collar jump
  limits (1e-7 mm for positions/displacements and 1e-5 MPa tensor/traction).
  Report all failures and both peak locations. No smoothing. No solver retry
  with different thresholds. Report time separately, no speed claim.
* Primary: does hybrid depth 3 improve both half-mm norms and reaction vs
  Uoffset0 and pass? Compare the incremental benefit of bands at every
  fixed hierarchy. Budget test: compare hybrid 1 vs bare 2, hybrid 2 vs
  bare 3 only if free counts differ by <=5% relative to bare. Count a
  win only for a passing hybrid with both primary errors strictly smaller
  and no worse reaction error, at both orders. Otherwise no demonstrated
  advantage at that budget. No inference to arbitrary parts, singular
  peaks, new geometries, convergence rates, skin or fitted-only U-splines.
