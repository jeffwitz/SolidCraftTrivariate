# Curved analysis hexes from sketches — offline handoff

Owner request, 2026-12-20. No change to native history, parent partition,
geometry or solver defaults, file formats, or production thresholds. Use
original quantized sketch data for geometry generation, **not** the fitted
boundary of the former analysis partition. Keep persistent geometry as a
separate validation target. A derived analysis copy is never a CAD edit.
Immersed THB remains the control. Previous H0 and O-grid failures stand;
their [branch contract](https://github.com/jeffwitz/SolidCraftTrivariate/blob/d56c8232/docs/capabilities/curved-hex-analysis.md)
is not a mandate to keep propagating old knots.

## Ordered gates for this workstream

These identify the deliverables, not approvals or results. Freeze a corpus,
held-out cases, independent oracle and budgets in a Claim commit **before**
measuring each. Capability tests alone do not open the next gate.

* **J0 / S0**: [source clock test](../results/recipe-rails-protocol.md),
  prior to cuts against another sweep. Keep incidence events explicit.
* **J1 / S1–2**: conforming rational swept O-grid around one opening, starting
  with C1 (perforated plate); prove the full 3D maps, traces and cover.
  [Through-annulus specification](analysis-annulus.md) · [J1 readback](../results/recipe-annulus.md).
* **J2 / S3**: bounded opening treatment, pocket bottom and round templates
  (C2–4); retain all protected interfaces and tiny physical design features.
* **J3 / S4**: two distinct crossing topologies with fixed neighboring faces
  on C5, before and after the bevel. If both fail, record a blocker and stop
  the full-hex route for the class; do not turn partial coverage into success.
* **J4 / S5–8**: coordinated intervals, transitions, propagation, face
  continuity, conditioning, certified restrictions, Bézier extraction and
  export error. No hanging nodes. No new interchange format by implication.
* **J5 / H4–5**: compatible C⁰ field first. Polynomial Q2 cannot generally
  reproduce rational cubic geometry. Verify reproduction, rank, patches,
  finite stiffness, equilibrium, quadrature and h-convergence. Compare P
  and U separately against FEM and THB at matched DOF and time budgets.
* **J6 / H6**: only then try U-spline extraction and prove actual physical
  gradient matching. Continuity labels and affine patch tests alone do not
  qualify a basis. No T-spline campaign or commercial licensing decision.

Use exact positive weights and strict closed-cell Jacobian bounds here;
D4 is unchanged elsewhere. Prove coverage and injectivity separately.
Volume is not generally rational (even a circular cylinder contains π);
use a domain identity or symbolic measure with an independent check, not
an equality of rounded volumes. Preserve physical boundaries exactly when
possible, otherwise require an end-to-end certified `APPROX` budget. Internal
guides need no distance guarantee. Distinguish field, map and domain status.
No extrapolation to all regular recipes or to topology stability across a
change of template, sizing, proof or classification regime.
