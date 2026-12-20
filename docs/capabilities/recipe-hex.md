# Curved analysis hexes from sketches — offline handoff

This document records the offline analysis studies. For the new shared
CAD and analysis construction, see [native straight sweeps](canonical-sweeps.md).
The earlier separate-copy controls remain unchanged.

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
  [Blind-bottom specification](analysis-pocket.md) · [J2b readback](../results/recipe-pocket.md).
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

## Reproduction and remaining hazards

Start with the exact replay commands in [J0](../results/recipe-rails.md),
[J1](../results/recipe-annulus.md) and [J2b](../results/recipe-pocket.md).
`recipe_annulus` accepts the through base only, `recipe_annulus --blind`
a top-opening blind base only. `annulus.known()` and `pocket.known()`
show the exact inputs used. The JSONL records are **diagnostics**, not
new native schemas. Preserve the separate mechanical baseline and keep
P and U independent. Current κ, speed and resource caps are frozen for
those studies, not product defaults. In particular integer layer placement
is a restriction, not a reason to round a user's requested depth.

* **C4: [isolated round](analysis-round.md) [passed](../results/recipe-round.md).** An equal-radius perimeter round on rectangular
  stock admits a useful meridional construction to test. Two faces of one
  regular quad cannot meet smoothly at the shared corner of two sub-arcs.
  Instead split the meridional quarter disk as a curved triangle into three
  quads (two arc segments and one core), with an interior vertex. Sweep
  along each rim with side length varying up to the exact miter. Matching
  the disk to straight webs and the central box requires common control
  degrees and gauges. J1's straight axial product bound is **not** enough:
  the varying length introduces a shear. Certify the full 3D derivative,
  face orientations, contact lines and miter coverage. Freeze the exact
  radius range, layer costs and an independent section-area integral first.
* **C2: [isolated collar](analysis-bevel.md) [passed](../results/recipe-bevel.md).** Use a genuinely non-conic spline, not a circular
  chamfer relabelled as a spline. Preserve the exact source wall. A metric
  bevel requires the offset normal, inside/outside choice, join policy and
  a cumulative deviation bound against the quantized sketch itself. Never
  substitute a homothetic guide or drop an unproved short end interval.
  Test both rim loops, the wall termination and the removed region, not
  just the total volume. Include transformed and reserved challenges.
* **C5: [first refusal](../results/recipe-cross.md), [J3-R passed](../results/recipe-cross-web.md)** for this frozen split only. Use `recipe-cross-web/after.jsonl.gz`, not the previous failed family. Its geometry is high degree (up to 24 by 8 by 2); never silently replace it by the Q2 field interpolant. Pressure P uses base clamp and planar top only, not the round. Track physical-gradient jumps, affine reproduction and total cost separately from the geometry tests. Keep earlier immersive controls; no assumption of a smoother fitted solution.

### Pressure pilot on J3-R (bounded J4 / J5 diagnostic)

[Protocol](../results/recipe-field-protocol.md) · [results](../results/recipe-field.md) · [replay](../../scripts/experiments/recipe_field/README.md).
Use the full audited after stream, never the first failed spacing rule.
Keep the same curved geometry while extracting the quadratic field with
local simple knots. Test the lifted field, not just its nonnegative THB
part. Keep corner values, clamp and trace equality under transfer. Report
patch tests, raw tensors, jumps on common fine tiles, quadrature changes,
free components and total work. The P pilot passes its own gate **but fails**
the superior-or-equal immersed comparison. Reference fields and previously
seen lines must never select refinement. New variants must declare those
lines exposed, reserve new controls and retain the original failure. No
C1 claim across macros, mesh export, generic hierarchy or U qualification.

### Graded pressure extension and next decision

[Turn protocol](../results/recipe-turn-thb-protocol.md) · [results and data](../results/recipe-turn-thb.md).
A face-graded T level reduces all eight VM differences versus L2, including
the four reserved lines. The numerical and transfer gates pass; the local
peak and strong comparison gates do **not**. Keep the same J3-R domain and
coefficient-level trace audit as controls. A/B/C/D are now exposed. Do not
use these stations or FEM values as refinement markers. Do not infer wall
peak or fatigue validity from the internal lines. [Stop adding levels for
DOF parity](../blockers/2026-12-20-fitted-thb-dimension.md): a nested space
cannot be smaller than its base. Before another claim, either count a new
reduced, affine-complete conforming base with room for local refinement, or
freeze genuinely matched resource budgets. A Schur complement alone is not
a smaller approximation space. J4 general transitions, J5 qualification
including U, and J6 remain open. No change to native geometry or defaults.

### C5 displacement follow-up (bounded J5 test, not a new product BC)

[Freeze](../results/recipe-dirichlet-protocol.md) · [Results](../results/recipe-dirichlet.md)
· [Replay](../../scripts/experiments/recipe_field/README.md#strong-displacement-controls-on-the-fitted-c5-mesh).
Retain J3-R and the pressure-selected L3 hierarchy. Prescribe only the
vertical trace over a union of complete horizontal top faces, base fixed;
the other components slide. No residual pressure. Use the independent
pointwise `Uref` FEM, not a mean constraint or pressure stresses. Distinguish
the common FEM travel from scaling a solution to each model's own mean.
Check the corrected trace on the selected faces and nonconstant motion on
unselected ones. Reject unproved selections; never turn a cut through a
face into a whole-face selection silently. The partial-mask test is L0,
not an accuracy comparison. This does not open J6 or qualify arbitrary
boundary conditions or contact. Earlier cost and peak failures stand.

### C5 triangular round substitution (offline C0 diagnostic only)

[Freeze](../results/mixed-bezier-protocol.md) · [results](../results/mixed-bezier.md)
· [stop](../blockers/2026-12-20-mixed-rim-stress.md). Do not reinterpret
J3-R as mixed or change its native output. On a disposable copy replace
only the isolated three-quad round strips with unrefined retained leg
traces. W/M require explicit common trace constraints; M also requires
higher-degree dependent extensions, not plain P2. R keeps the original
piecewise traces. Closure and global mechanical checks alone are not
local qualification. The supplemental pressure test fails on the straight
strips; three groups remain unresolved. Keep the existing H control and
all failures. No opening of J6, production export or article change.

### Blind-floor geometry screen before THB

[Experiment](../results/blind-floor-prisms.md). On a disposable copy,
A bridges the two four-arc turns into the original four-lane chain with
two genuine triangles and two quads per end. Require a straight rear
sweep, exact ordered boundary correspondence, identical layer planes,
positive closed Jacobians and certified condition. Keep H in production;
the fixed-mantle operator is not a loaded-solid or stress qualification.

### First traces before any mixed hierarchy

[Protocol](../results/physical-trace-budget-protocol.md) · [evidence](../results/physical-trace-budget.md)
· [blocker](../blockers/2026-12-20-physical-trace-budget.md). On homogeneous
regular internal faces test the assembled physical derivative, including
the affine correction and its transverse one-ring terms. Match geometry
and C⁰ first; use a single physical normal. A nonzero rational witness
rejects continuity. Finite agreement does not prove a face identity.
Do not impose global C¹ by taking the full L0 kernel or by matching the
nine/six nodal derivatives only. Demand local approximation witnesses,
essential-mask compatibility, and transfer of the actual corrected field
before any new hierarchy. The axial-only plug patch is a construction of
local variations, not an approved global space, accuracy comparison or
change to native automatic continuity.

### Axial product stacks: complete L0 mechanics before hierarchy

[Protocol](../results/axial-floor-fem-protocol.md) · [comparison](../results/axial-floor-fem.md)
· [blocker](../blockers/2026-12-20-axial-floor-fem.md). Separate unloaded
face compatibility from the full elastic solve. On the exact product stack
only, use the physical length-weighted Q2 line injection and smooth the
vertex-gradient interpolation at span ends in every incident cell. Include
all perimeter lines, transverse stencils and physical supports, and compare
with the **same** correction without the constraints. This is an offline
kinematic control, not a new default. H1/A1 remove the axial jumps but
fail the central pressure-band non-deterioration gate. Preserve the C⁰
controls, unresolved FEM populations and failed opening profiles. No
ranking, new hierarchy, native-space change or manuscript update.

### Independent blind-edge reference before axial enrichment

[Protocol](../results/floor-oracle-protocol.md) · [reference](../results/floor-oracle.md).
Use the independent graded pair N0/N1 on both complete station sets,
without backfilling from L4/L5. The 5% gate resolves 14/16 groups per
panel, **not** the central wall in either load. Preserve the old FEM pair
and all previous failures. No peak or fatigue inference. The companion
[degree comparison](../results/cubic-axial-protocol.md) was fixed before
this readback; it is not permission to tune faces or start a hierarchy.

### Axial degree vs smoothness at the blind floor

[Locked protocol](../results/cubic-axial-protocol.md) · [full comparison](../results/cubic-axial.md).
Retain both c and s as offline comparators on verified product sweeps.
Cubic s passes the central pressure comparison at <1% change in global
free dimension versus quadratic 0; c is at least as important a control.
Both worsen mantle RMS and miss the outer band and wall ends. The N pair
cannot rank c vs s or Hs vs As. No automatic selection, general physical
p-completeness, hierarchical nesting, production or paper change.
[Stop](../blockers/2026-12-20-cubic-axial.md) pending a new owner choice.

### Two-sided transverse modes at the blind lip

[Locked protocol](../results/transverse-mantle-protocol.md) · [comparison](../results/transverse-mantle.md).
The owner selected the transverse experiment. The same 442 scalar modes
extend c → d and s → e, with C⁰ across the mantle and no change to the
axial joins. Retain the graded and original FEM pairs, the two regression
panels and the separate new panel. Do **not** make d/e the default: both
miss the earlier outer lip checks, increase mantle RMS, and fail to
separate target gains from FEM spread. Wall band unresolved; opening
profiles still fail. [Stop](../blockers/2026-12-20-transverse-mantle.md)
for a reference vs subdivision decision. No hierarchy or article change.

### Fitted FieldCraft readback

Capability: **offline archive adapter**, not a new constructor, job format,
active CAD binding, convergence result or solver. This is postprocessing of
only the fixed [C5-P](../results/recipe-turn-thb.md) THB study. Reuse the
existing software, assertions enabled, and audited J3-R nets. Verify mesh,
field, stress and summary digests, clamp, dimension and numerical inverses.
Reject missing, ambiguous or nonreproducing samples by the original physical
probe checks before publishing. Retain one-sided gradients evaluated with
the affine correction and actual rational Jacobian. No geometric or analysis
approval follows from VTU polygons, display interpolation or reported peaks.
Linear subcells are just for display and are not a mesh for reanalysis.

Use the [inspector commands](../../scripts/experiments/recipe_field/README.md#inspect-the-archived-fitted-c5-pressure-field-in-fieldcraft)
for volume and boundary. The generic display lattice tests include 52 seeded
scale/rotation/translation cases, winding, centre sampling, opposite traces,
nonfinite values and altered archive identities. Integration reopens the two
exports through the external FieldCraft reader; the extra stress view is opt-in.
A changed design requires new maps and a new solution; never use the archive
as a fallback, and never identify an immersed variant as the fitted field.
