# Annular pressure under a sharp counterbore

The initial global mesh sequence and its finer continuation did not
separate changes in the FEM reference from changes in the cubic field.
The independent locally graded tetrahedral pair then stabilized to
0.107% in energy and 0.175% in vector displacement. The one frozen
pressure-footprint refinement still missed the two 0.5% gates (0.545%
and 0.614%). Keep the failure, the same 320 probes and the previous
body. No more parameter search on this fixture.

The reaction is balanced. It does not certify local displacement.
The comparison does not isolate trace approximation, quadrature or
radial/height discretization as the cause. The annular load terminates
at a sharp corner. The global norm is dominated by nearby probes.

Options for a separate, predeclared study are a directional convergence
test on an independent family of annular steps or an axisymmetric
reference on a one-hole control to separate geometry from load transfer.
Keep the pressure command experimental. No owner action is required
to retain the current defaults. A new accuracy study needs an explicit
choice of scope before further measurements. No threshold relaxation,
stress claim or default switch.

## Follow-up · 27 December

The predeclared [directional study](../results/pressure-shoulder/README.md)
resolved two independent axisymmetric steps with combined planar and
axial grading. The one frozen transfer to the earlier plate passed
energy at 0.431013% but failed displacement at 0.515462%. The previous
footprint attempt and this joint attempt therefore do not close the gate.
Stop accuracy work on the plate. Keep the 0.5% criterion and all failures.

The error is concentrated near the load in both the reference change
and the IGA to FEM comparison. The present reference change exceeds the
margin by which the displacement gate failed. It cannot certify which
discretization accounts for that excess. Replacing the reference after
the fact would break the protocol. An independent reviewer could first
check the frozen pressure group, probes and the two stored FEM fields.
A new scientific campaign needs a separate scope decision, for example
a new non-axisymmetric family with an independently converged reference.
No additional tuning, use of held-out drawings or route change.

## Independent review completed · 27 December

[Three-level external FEM and local replication](../results/pressure-shoulder-review/README.md)
show that the original T2 reference itself differs from the finer
solution by more than 0.5% for both quantities. The unchanged joint
IGA field meets both numerical targets against the finer mesh in
both runs. Retain the original failed decision and stop tuning this
part. Next evidence should come from a new transfer with independent
reference checks. The review does not certify local stress or the
extrapolated reference error.
