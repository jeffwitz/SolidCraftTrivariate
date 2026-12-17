# Automatic transverse placement from the mixed atlas

Freeze before running the new methods on the known two-cut solid.
The [matched experiment](mixed-matched-five.md) supplies comparison
data only. Its earlier16 entry (65,970 free components, 49.01 s)
is the primary comparator. The mixed16 entry used the earlier hierarchy.
Use the same [FEM archive, probes and gates](mixed-matched-five-protocol.md).
P5 has 995,340 free components and took 105.78 s. This part is known.
Keep Y = −14 mm as a transfer check after committing the scoring code.
Do not infer performance on unseen parts from these planes.

## Fixed inputs and choices

* Use the previous feature and job hashes, remove the cached body, require
  identical partial and strip streams with the previous digest, and solve
  on the strips with divider cancellation. End traction −1 MPa, full base
  clamp, E = 70000 MPa and Poisson ratio 0.33. Regenerate frame, marks,
  extension, stiffness and load. No earlier field, masks, FEM values,
  inspection locations or case-specific placement in the solve.
* Use the [automatic option](../capabilities/mixed-curvature-thb.md)
  from bd8dbc57, base count 21 and depth limit five. Compare curvature
  alone then one pilot at the default uncut budget of 65,000. Also run
  curvature alone at 80,000 uncut components to measure the tradeoff
  against unused budget. Report all three, even if they coincide.
  Keep the prescribed angular thresholds and the two-level pilot.
  A field with more than 65,970 actual free components cannot win.
* Use the existing Rust assembly helper and MKL as before. Use section
  primitives at order 23. Replay the final hierarchy at order 27 to
  check integration, independently recomputing the reduction and
  verifying its digest. Require unchanged reduction and masks and
  the previous limits of 2% relative profile L² change and 0.2% energy
  change. Replay is a separate check outside the timing. Count wall
  sampling, planning, all pilot work, integration, assembly and solve
  in calculation time. Report geometry preparation separately.
  Timing is a single observation on this system. The change includes
  a different integration method. No claim about asymptotic speed.

## Decisions

Apply the previous P5 absolute tests including both rasters, the 1 mm
amplitude and norm tests and equilibrium. Require all those checks plus
the integration check for either comparison below.

1. Accuracy win at no more free components. On **each** 0.5 mm profile
   require lower relative von Mises L² than earlier16, no larger worst
   relative peak magnitude error across the two profiles and the same
   maximum stations as FEM. Report tensor errors separately.
2. Comparable accuracy at lower observed cost. Require at least 10% fewer
   free components and 10% less calculation time than earlier16. At 0.5 mm
   both relative von Mises profile norms and both peak differences must
   stay below 1%, both tensor errors below 2%, and maxima within 0.1 mm.
   This does not constitute a win on accuracy.

Keep any failed gates. The 1 mm peak location on the first plane remains
diagnostic. Compare pilot benefit on the same budget, without using FEM
to place marks or fitting new settings after inspection. No global
U-spline field, new default, limiting surface peak or universal superiority.
