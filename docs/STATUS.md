# Project status

## Current state

The kernel edits persistent trivariate NURBS volumes directly. The public
edge operator is `edge_ops::treat_edges`. SolidCraft supplies a semantic
selection and commits the resulting native operand as one reversible edit.
The development priority is generated coverage and transaction latency for
the three recently added classes below. The side-pocket work is suspended.

| Geometry or adapter | Evidence and limits | Active contract |
|---|---|---|
| Prepared extrusion-parallel edges | Generated convex and reentrant prism workflows cover fillets, equal and unequal chamfers, replacement and replay. Parent identities and protected traces persist. Knots may adapt on replacement. | [Embedded edges](capabilities/embedded-edge-treatments.md) |
| Vertical edge ending on a pocket floor | A straight orthogonal reentrant edge can reach the planar floor of a rectangular blind pocket. Coupled support edits must preserve the material below the floor. Results on other pockets are exploratory. | [Floor termination](cad/embedded-edge-operations/termination-l6a.md) |
| Upper and lower rims of a spline through-opening | Captured stock passes native fillet, symmetric chamfer, opposite-rim edits and replay. Admission requires a closed rim and a certified, separated offset strip in its collar. | [Opening treatments](capabilities/embedded-edge-treatments.md) |
| Straight exterior cap edge | The upper bound on setback comes from the editable layer and material clearance. A straight radial-sector perimeter edge with perpendicular end planes has an end-to-end desktop witness. | [Perimeter construction](capabilities/embedded-edge-treatments.md) |
| Adjacent exterior chamfers | Two equal-setback bevel operations may have different sizes. The witness checks exact overlap volume and replacement of the earlier operation. Mixed fillet junctions remain open. | [Perimeter construction](capabilities/embedded-edge-treatments.md) |
| SolidCraft ribbon | Native edit, replacement, selection, Undo/Redo and save/reopen have desktop evidence on SolidCraft 0.52. A previous 88 s adjacent-chamfer transaction includes host, plugin and kernel work. | [Adapter contract](capabilities/solidcraft-embedded-vertical-edges.md) |
| Side spline pocket after edge edits | At 1 mm the spline makes a closed pocket on rectangular comparison stock. The twelve-parent edited stock requires a conforming backing transition. At 12 mm the tool also intersects the original opening. The ribbon refuses the edited-stock cut. | [Reproduction and geometric obstruction](blockers/2026-12-03-spline-pocket-on-treated-side.md) |
| Other section and interchange work | One-sided curved section loops have a qualified planner. Design-face export and direct records have family- and host-specific limits. Compatibility readers remain available. | [Curved sections](capabilities/curved-sketch-sections.md), [design topology](capabilities/design-brep.md), [legacy treatments](capabilities/edge-treatments.md) |

Use the [construction guide](rtd/reference/kernel-philosophy.rst) and
[parent contract](capabilities/native-nurbs-volumes.md) for the distinction
between a persistent volume, a knot span, a temporary Bézier cell and a
design entity. CI is manual. Use [the validation tiers](validation.md) for
development and milestone qualification. Prior measurements and superseded
host workflows remain available in the
[dated status snapshot](https://github.com/jeffwitz/SolidCraftTrivariate/blob/c6809c4417649146849b8a02f43c449baa9dfad7/docs/STATUS.md).

## Fixed owner decisions

| ID | Decision |
|---|---|
| D1 — ownership | The kernel owns native bodies. The plugin refuses host construction, including host Booleans with native tools. Mechanical solves require a native body. |
| D2 — approximation | Certified approximation defaults to `APPROX = 1 µm`. It is configurable per request. A value above 10 µm requires an explicit request field. |
| D3 — persistence | Store the native operand in a sidecar in the document companion directory, keyed by host feature identity and content hash. STEP carries only the key and hash. Continue reading legacy STEP-comment operands. |
| D4 — geometry before analysis | Boundary-parametric singularities, including collapsed rows, rails, edges, vertices and complete faces, are admissible when physical geometry is certified: target error, exact interfaces, closed shell, full material coverage, and no fold, reversal, self-intersection or overlap. No strict positive Jacobian is required on the entire closed parameter domain and singularities are not limited to contact rails. Record their locus. IGA qualification is deferred and is not a CAD-construction gate. Prefer existing supports and fewer logical volumes; do not repartition solely for deferred simulation. See [decision](decisions/2026-11-30-cad-first-singular-geometry.md). |
| D5 — order | Qualify lines and circular arcs first, certified offsets of general rational curves next, and vertex junctions last. |
| D6 — persistent NURBS parents | Preserve the useful knot-placement strategy. Knot refinement and Bezier extraction must not split logical volumes. Make NURBS parents authoritative; compare differently refined faces through temporary common refinement. A persistent split requires an explicit geometric/topological reason and lineage. See [decision](decisions/2026-12-01-native-nurbs-parents.md) and [migration contract](capabilities/native-nurbs-volumes.md). |
