# C5-P: fitted hierarchical pressure pilot, preregistration

Claim. Parent `b9a28cef`, no changes to solver defaults. The owner asks to
continue through simulation and THB on the crossed piece. Narrow J4/J5
**diagnostic**, not full qualification, export or a U-spline claim. No new
CAD approximation, immersed stiffness, tetrahedra or old fitted parents.

## Design lock before measurement

* Input only J3-R `recipe-cross-web/after.jsonl.gz`, raw digest beginning
  `a28ec0f337f32592` (require full match in report). Geometry uses every
  control and weight. Use its already coordinated 1:1 incidences. J4 pilot:
  recover oriented topology by exact corners after J3 stream audit. Match
  every interior face, uniform Q2 trace extraction at level zero. Refinement
  is **field only**. Truncate in a shared face frame, test equality at the
  finest interface level. No hanging field unknowns. Keep macro interfaces
  C0; no assumption of physical C1. No Q2 geometry export.
* Base clamp (all components), 1 MPa inward on planar top only; E=70,000
  MPa, ν=0.33. Pressure P throughout. Use open quadratic Bernstein fields on
  each macro with shared traces. Correct the missing physical affine modes:
  let D=F−I₂F with I₂ the elementwise tensor interpolant at endpoints and
  midpoints. Add D dotted with the Q1 blend of gradients fitted at vertices
  to incident edge differences of the **actual vertex values** (tangential
  fit on the clamped plane). The lift vanishes at vertices, has matching
  traces and stays fixed under refinement. Verify affine reproduction,
  not just constant sum. This is a linear enrichment of a THB trial space,
  not polynomial Q2 geometry or an orthogonal projection.
* Dyadic simple knots in each marked macro, retaining C0 between macros.
  Fine functions only on full supports, remove covered coarse functions,
  recursively drop selected fine coefficients from the others. Require
  nonnegative, unit-sum THB **before** the affine lift (no positivity claim
  afterwards), matching traces and nestedness. Use true global re-solves.
  L0 unrefined, L1 all macros touching a through/lateral wall, bevel or
  blind bottom. L2 within L1, select up to 160 macros in descending order
  of integrated squared **traction jump** on incident interior faces after
  L1, stable index tie break. No FEM probes, error or field to place knots.
  Record actual active counts and compare hierarchical dimension with full
  uniform subdivision. Stop a level before exceeding 450k free components
  or 15 GiB per process. Report incomplete stages as such.
* Tensor Gauss 4 per subspan for development, repeat L0 and last completed
  refinement at 6. Default report higher order if available. Require relative
  inter-order change <0.1% energy and <0.5% each primary VM profile. Keep the
  same L2 selection for both. Freeze tests: generated affine box and a
  non-polynomial curved pair with a coarse/fine face, shared trace and
  gradient check, manufactured constant strain and rigid modes. Require
  relative affine/trace errors below 1e-8, no inverted samples, no singular
  SPD factor, relative residual and net imbalance below 1e-8, pressure area
  and volume within 0.01% of J3 geometry. Report jump RMS and worst sampled
  traction jump. Quadrature and point checks are diagnostic, not proofs.
* Comparators, never used for assembly: `opening-bevel-fit` P5, P4 FEM and
  q8 native immersed; SolidCore sketch replay direct 1 µm, `b448e112`
  `solidcore-replay/metrics.json` SHA256 `29a74be30f302a3b91e87a8826adaa8b9f43ad97eabbd390b68f85ef6faab321`.
  Known layouts; use all 2,224 stations per line in `opening-bevel-fit/stresses.npz`
  `eacd156572c59e0be551caa54cb59668228a3c297a8b53a96ffdb6745264bcc5`.
  Report L2(VM) relative to P5 without shifting peaks. A/B at 0.5 mm primary,
  A/B 1 mm withheld transfer readback after placements locked. Reject any
  missing point. Also measure energy, peak values, positions and times. P4 to
  P5 spread is not an error bar. Close but not identical recipe domains.
* Pilot goal: <1% energy and <3% each primary line versus P5; refinement
  should decrease **both** primary errors vs L0 and not worsen energy error.
  Strong goal: no worse than **both** immersed comparators on energy and both
  primary lines at no higher free DOF. Report accuracy and cost separately.
  No matched-time or general convergence claim. A miss remains a miss. U,
  J4 transitions/export, qualified J5, J6 and production stay separate.

## Explicit repair before re-solving

`aba09c46` stopped at assembly, L0 q4: max affine error 0.00081419372,
no pressure solution. The tangential fit at base vertices recovers only
two derivatives. The plane has D_z=0, but its adjacent hexes need not.
Retain this failed check; additionally recover the normal row on incident
off-plane edges by least squares **after subtracting** tangential predictions.
No off-plane value can influence the clamp. The strengthened curved pair
perturbs the normal middle row with nonuniform weights. Same thresholds,
levels, resource ceilings and controls; no solution, indicator or profile
was read before this change.
