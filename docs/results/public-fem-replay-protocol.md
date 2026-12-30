# Claim. Public STEP replay and a one-sided stress check at a smooth shoulder

Frozen before the new runs, 2026-12-30. This is a finite comparison, never a
solver qualification. The reviewer's values and the two suspected failure
modes are already public. The nine examples are a replay set, **not blind**.
The new controls below are held out of runner development. No result from
one set changes the acceptance limits for the other.

## Inputs and run ledger

* Import the unmodified corpus from `7d2d441a8bee2323705f7d92e254cf89d331d4ee`
  (benchmark tree `354e588f7d6b1710e4b5781dd010f6e43d65cc05`). Keep the
  author's table, figures and explanation as provenance. Do not select
  cases by what builds. Include the two-step half lug. Its full drawing
  is an additional CAD check. The seven diagnostic histories have no
  load case and are outside the nine-way comparison.
* Use kernel `81508f678877d60d043239bc1bebea3643dc9fa3`, paired FieldCraft
  `a45157dae47becf7adad8a14c63b164ad66f0469` or their tree-identical
  merges. Record hashes. Rust release, Code_Aster 18.2.1, Gmsh 4.15.2.
  Same labelled STEP exported from the engine that runs the spline case.
  Check the single body, selected groups, positive areas, volumes and
  probe coordinates. Keep raw JSONL per run. Separate refusals, skipped
  sizes, failed processes, missing probes and non-finite quantities.
* Run **every** declared IGA setting (six or eight, ten steps, 68 records)
  and all three TETRA10 sizes uniform and with the original 1.8 multiplier
  and edge grading (60 records including any skips). Keep the original
  700,000 displacement unknown cap for the latter and the engine's budget
  for the former. Report any missing or newly refused row versus the
  imported table. Report new passes separately. No silent retries or
  replacement by the nearest completed level.
* Keep all 34 lug stations for the curve. Repeat its Code_Aster ladder
  without embedded stations, as in the original energy comparison. Compare
  energies **by step**. Add displacement and the six components at identical
  points before computing norms or von Mises for the lower half. Do not
  add maxima or report the half-structure energies as the full lug work.
* For each case and step publish the largest completed strain energy on
  each side, its grid and displacement DOFs, and the signed relative
  difference (IGA minus FEM, divided by FEM). Also give the change across
  the two finest completed grids of each family where defined. Report
  near ties and refusals. An upper observed energy is a descriptive
  statistic. With different geometry approximations, quadrature, loads
  and non-nested spaces it does **not** order accuracy. No timing claims.
  Check the IGA table against the imported rounded energy (relative
  tolerance 1e-5), counts and refusal status, STEP volume versus host
  (relative 1e-6). Gmsh is not guaranteed bitwise repeatable. Flag changes
  in maximum FEM energy above 0.5%, without tuning the mesh to match.
* Reserve at least 100 GiB on the workstation. Run one numerical case at
  a time. Dispose of only the current run's private mesh and solver scratch
  after writing a receipt. Keep the prior run on restart.

## Stress and attribution

* Read the six components directly, in MPa. Compare largest algebraic
  principal stress, von Mises, traction on the free arc and the whole
  tensor. Track the independent TETRA10 recovered nodal stresses at the
  original 5, 10, ..., 45 degree stations. They are recovered values,
  not an exact solution. Measure the 35 to 40 degree change without
  assuming that it is an interface jump. The supplied 219 MPa marker is
  an axial-only support calculation. Use the actual fixed base for our
  common reference.
* Independent check: solve the exact meridian with quadratic axisymmetric
  elasticity, including hoop strain and radial measure. Use a curved
  coordinate band at the radius, regular cells elsewhere, and direct
  gradients. Verify uniform tension on a straight annulus. Use at least
  three nested resolutions, doubling intervals, a minimum of 16 arc
  intervals on the first, no fitting to IGA. Compare clamped and axial-only
  base conditions with the same traction. Require relative change in energy
  below 0.1% and in the sampled principal profile below 0.5% of its peak
  between the last two levels for a numerical stress reference. Otherwise
  refine both by the same rule, or leave accuracy indeterminate.
* Check the actual map, cell corners, contacts, parent and span transitions.
  On the current native body use the six specified grids, plus uniform
  spacings 12, 8 and 6 mm where admitted. Probe the full arc 0 to 90
  degrees at 1 degree intervals and both sides of any internal meridian
  joint at 0.1, 0.01 and 0.001 degrees, without averaging. Measure in the
  meridian of the original points. Hold out the azimuths 17 and 31 degrees
  for the same check. Rotate tensors to the cylindrical frame. Compare
  displacement continuity, stress and traction separately. At exact
  singularities leave undefined stress undefined. Report unlocated points.
* Control the placement of the join. Run the same 3D parent solver on a
  separate exact annular band with its two ends at the contacts and the
  same material and loads. Compare an unsplit arc, a split at the observed
  internal station and a shifted rational station. Keep radial and
  circumferential partitions fixed across this control. Also compare
  doubled Gauss order on one affordable matched grid. No CAD replacement
  or change of production defaults. Identify any changes of basis or
  parameterisation along with the changed seam. Where feasible, change
  only field knots at the actual joint as a second control.
* A localized discontinuity means a non-vanishing one-sided gap, stable
  within 0.5% of reference peak from 0.01 to 0.001 degrees, with gap
  exceeding 2% of peak. A high gradient across five degrees alone does
  not meet this test. Attribute it to a geometric singularity only with
  map evidence and a controlled change. Otherwise distinguish ordinary
  weak derivative continuity, inversion, quadrature and field resolution.
  Apply the existing local goals, peak within 2% and pointwise component
  and von Mises errors within 5% of the reference peak, no omitted strip.
  Give the maximum principal profile discrepancy as well. A failed
  accuracy gate stays failed even if a separate control passes.
