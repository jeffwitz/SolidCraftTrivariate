# Witness reception, fixed before execution

Use the paired Rust output of `write_owner_iga_comparison_bodies` on b298b381,
without changing either native control net. Apply the historical M3 load
(1 MPa inward on the top annulus, bottom clamp, E=210000 MPa, nu=0.3).
Use rational Q2 fields, with C0 interfaces and degree multiplicity for newly
inserted analysis span breaks. Evaluate refinements 1, 2 and 4 for each fill.
Check tensor q8 against Duffy q8 and Duffy q12 on the compact coarsest grid.
Use local two-triangle Duffy integration only in transverse corner cells.
Compare the two parameterizations by compliance under refinement, not coefficients.
Require relative force balance and linear residual below 1e-8, variation of
compact compliance below 1e-5 between Duffy orders. Report the full stiffness
matrix quadrature sensitivity separately. Limit any conclusion to this witness.
The exact center-map test must establish strictly positive homogeneous weights,
rank two on each singular edge and positive inward first derivatives of the
oriented determinant numerator. Check Bernstein coefficient signs on the
entire patch to exclude other zeros. Reject unsupported input.
