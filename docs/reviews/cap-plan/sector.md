# Cap sector regression against 9eb2e805

Capability checks on the six known seeds. Run `make check-cap-history`
with SEEDS unset and `cargo test --profile iter --test cap_plan_t2`.
Run the jacobian3 and alternate_corner_plans library tests for generated
corner and partition checks. The external diagnostic patch is excluded.

| Stage | Admitted edits with plans | Fold refusals | Inconclusive |
|---|---:|---:|---:|
| Previous | 1225/1284 | 48 | 11 |
| Exact edge witness only | 1225/1284 | 57 | 2 |
| End-section preflight and bisector trials | 1229/1284 | 53 | 2 |
| Including oblique frames | 1233/1284 | 49 | 2 |

Construction still succeeds for 143/144. The initial trapezoid failure
is outside the edit counts. The two replication seeds remain at 401/420.
The four further seeds reach 832/864. Overall U outlines reach 68/96
and tilted holes 169/188. Every admitted edit returns a nonempty plan.
This does not test the solve on every body.

The fixed-partition test thin_cap_folds_are_refuted checks all nine newly
proven folds independently of subsequent recovery. Two exterior R1 cases
remain inconclusive, 123456789abc/gen12 and 9a7b36c8ed04/gen18. An
inconclusive certificate does not establish a fold or its absence.

On 41af20cdb975, gen10 outer (with a blind pocket) and gen16 hole1 now
pass both radii and both chamfers. R0.5 replay uses variants 18 and 22,
respectively. Both snapshots reproduce the body exactly. Eight keys were
removed from the T3 refusal allowance. See [remaining failures](../../blockers/2026-12-12-cap-sector.md).

## SolidCraft desktop

Isolated profile, packaged design ribbon, default guest limits. Sketch
the gen16 U at 84 by 60 mm with a 36 by 32 notch, circle (42,14) R6
and polygon (11,35), (19,41), (13,49), (5,43). Extrude 6 mm.
The initial harness expected four edges and stopped before dispatch.
The top polygon actually has eight host segments. Selecting all eight
and applying R0.5 completed in 17.57 s wall time including control overhead.
The plugin reported native, section_rebuild, ten parents, zero unchanged.
This is a repartition and does not demonstrate locality.

Bottom clamped, top traction (0,0,-1) MPa, E=70000 MPa, nu=0.33,
certified polynomial Q2 Rust h0 q8. The desktop receipt reports 1812
free DOFs, energy 0.122717485498 N mm, Z reaction 3653.902664537 N
and a VTU. Independent loaded area: 84*60 - 36*32 - 36*pi - 11² mm².
