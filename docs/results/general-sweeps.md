# Parallel lofts and tangent sweeps on regular sections · 22 December 2026

**Not qualified as a whole.** The new Rust route keeps one NURBS parent per
section chart, even through multiple bends or levels. The tube below has six
parents across seven intervals, not six new volumes per interval. Geometry,
strictly positive closed-span Jacobians and the κ₂ bound are separate results.
**Analysis is deferred.** No inference about stiffness or local stress.

[Protocol `0e36b1ad`](../plans/2026-12-22-general-sweeps.md) · [Raw rows, controls and timings](general-sweeps/README.md) · [Build and edit](../capabilities/station-recipes.md)

| Frozen code | Class tested | Required | Observed | Numerical gate |
|---|---|---:|---:|---|
| [L1 `0c07184d`](../capabilities/regular-sections.md) | Regular sections, planar κ₂ ≤ 50: edge + grid; stars | 152/168; 84/120 | **167/168; 112/120** | Met |
| [L2 `c296fc0e`](../capabilities/station-operator.md) | Extrusion and off-axis quarter turns vs both existing builders | 50 pairs | **50/50** | Met |
| [L3 `113c5872`](../capabilities/ruled-lofts.md) | Parallel ruled lofts, moving holes ±20%; named transitions, spatial κ₂ ≤ 50 | 45/50; 10/10 | **50/50; 10/10** | Met |
| [L4 `232d271a`](../capabilities/path-sweeps.md) | 1–6 tangent quarter bends: geometry at ≥1.25 directional half-widths; κ₂ ≤ 50 at ≥2 | 50/50; 45/50 | **50/50; 50/50** | Met |
| [L5 `0d4e3859`](../capabilities/station-recipes.md) | Replay, edit or atomic refusal, one valid STEP solid with one shell and matching moments | 20/20 per law | **20 extrusion, 18 turn, 20 loft, 20 sweep** | **Failed: 78/80** |

**Controls incomplete.** Interior quadrature probes are not paired with
just-outside probes throughout the draws. Named lofts and L5 lack independent
inverse classification. The numerical results above are
not unconditional passes. The four illustrations have 60 additional inside/outside
classifications including transformed copies; these do **not** fill the missing
draw controls. No repeated draws or changed thresholds.

| Spatial tube | Square to circle | Three levels | Twelve openings |
|---|---|---|---|
| [![Tube and bore](general-sweeps/tube.png)](general-sweeps/tube.png) | [![Square to circle](general-sweeps/square-round.png)](general-sweeps/square-round.png) | [![Two ruled intervals](general-sweeps/three-levels.png)](general-sweeps/three-levels.png) | [![Plate partition](general-sweeps/plate.png)](general-sweeps/plate.png) |
| [STEP](general-sweeps/tube.step) · [Recipe](general-sweeps/tube.recipe.json) | [STEP](general-sweeps/square-round.step) · [Recipe](general-sweeps/square-round.recipe.json) | [STEP](general-sweeps/three-levels.step) · [Recipe](general-sweeps/three-levels.recipe.json) | [STEP](general-sweeps/plate.step) · [Recipe](general-sweeps/plate.recipe.json) |

**Three reasons for a non-pass; no impossible inputs identified.**
Nine planar bounds were unresolved (`edge/1/16` and eight stars). Five
spatial bounds were unresolved on the separate ±50% loft series (`strong/4`
for example, **45/50**, no gate). Neither means a proved excessive κ₂.
Two full turns (`revolution/2`, `revolution/16`) each enclose one cavity.
OCCT validates one solid with **two** shells. Separate readback agrees with
analytic signed volumes and centroids; the one-shell criterion still fails.

**Limits and decision.** No singular fallback or refitting of unmatched free-form
loops. Loft correspondence uses compatible collars or a common translation and
positive axis scaling. Rational path data only; no general spline spine. The
reserve lots were not started. [Decide for a future protocol](../blockers/2026-12-22-station-shells.md)
whether to check the shell count implied by the design rather than a constant.

[Rebuild all four exports and open the interactive viewer](general-sweeps/README.md#rebuild-the-four-illustrations)
