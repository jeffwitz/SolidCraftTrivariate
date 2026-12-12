# Capability | Planner caps through certified span preparation

## Protocol

The original probe was reconstructed from the owner's listing on
15f586bb. The same seed 0x6e0d20261204, 24 ring bodies and 42 targets
are used in the permanent integration test. Start each edit from its
own unchanged base. Select by operation lineage, never by STEP ordinal.
Test upper fillets at 1/2 and 1/5 mm and lower equal-distance chamfers at
1/2 mm. The probe budget of 200000 temporary cells isolates admission
from application budgets. It does not change the default solver budget.

| Operation | Baseline CAD | Baseline plans | New CAD | New plans |
|---|---:|---:|---:|---:|
| Base | 24 | 24 | 24 | 24 |
| Outer fillet 0.5 | 14 | 3 | 20 | 20 |
| First hole fillet 0.5 | 16 | 10 | 16 | 16 |
| Outer fillet 0.2 | 15 | 3 | 21 | 21 |
| First hole fillet 0.2 | 18 | 10 | 18 | 18 |
| Outer chamfer | 20 | 20 | 20 | 20 |
| First hole chamfer | 16 | 16 | 16 | 16 |

The suite fails on a newly refused target or on any accepted edit lacking
a plan. The explicit residual CAD refusal list permits future improvements.
No claim of a general success rate follows from this regression corpus.

## Inspection of the three failures

* Four treated walls can make the Coons localization identically one.
  At the top contact the axial height derivative then vanishes even
  inside the cap. A full face is outside the declared CAD rail set.
  On an inconclusive four-wall fillet only, halve interior localization
  coefficients and rerun the same exact CAD proof. The displacement,
  weight, profile endpoints and four side traces are unchanged. A
  previously certified construction keeps its original parametrization.
* At gen12 outer, three zero rails meet. On patch0 the numerator has
  degrees (7,7,11), no negative coefficients and one additional zero
  index (6,1,11) outside the rails. Simple-rail bounds do not apply.
* At gen12 first circular hole, patches 2 and 4 each have one zero rail
  at u=1,v=0 and a separate zero vertex at (0,1,1). All remaining
  coefficients are strictly positive. A proof that only allows one
  isolated vertex on the entire source or only rail zeros misses that
  combination regardless of depth. The same pattern occurred on gen18.
  At gen06 first hole 0.2 a transverse first coefficient vanishes at
  the end of one rail. No depth or tolerance was relaxed.

## Scope of decisions

The strict API is opt-in under the approved CAD-first decision D4.
The ordinary CAD transaction remains available if a mechanical budget
is inadequate. No automatic substitution of geometry on analysis failure.
A successful plan certifies local integrability, not conditioning or
accuracy of a full solution. The remaining fold or inconclusive refusals
are geometric and do not enter the mechanical certificate.

For O2 prefer a regular corner where it preserves the design and traces.
For O3 reconstruct shared supports jointly with exact exterior traces.
For O4 leave ambiguous reentrant junctions refused pending a target surface.
For O5 keep unsupported mixed radii refused pending a transition rule.
These are recommendations, not new owner decisions.

## Reproduction

```sh
cargo test --profile iter --test cap_plan_t2 -- --include-ignored --nocapture
cargo test --profile iter --lib -- mechanical_job::polynomial nurbs_body::map_class extracted_space::quadrature
```

The optional growth diagnostic adds 20 successive fillets, alternating
top and bottom on ten square through holes. Record parent count, control
points and serialized body bytes after each edit. This does not isolate
the cost of global propagation. Performing two edits per hole gives a
different history from repeatedly editing one neighborhood.

## Replay and size diagnostics

Three histories were constructed using NativeFeature, serialized, read
back and solved at q6 and q10 with automatic integration. E=70000 MPa,
Poisson ratio 0.33, fixed start, traction (0,0,-1) MPa on end.

| Top fillet | Cells | Integration regions | Energy q6 (N mm) | Energy q10 (N mm) |
|---|---:|---:|---:|---:|
| gen00 outer | 2 | 29 | 0.166549234687 | 0.166549233057 |
| gen12 first circular hole | 22 | 74 | 0.036251346355 | 0.036251327999 |
| gen12 outer | 22 | 118 | 0.031404459201 | 0.031404435656 |

All six relative residuals were below 1e-12. For the rectangle an
independent check integrates the inset cross-sectional area over the
fillet height. It agrees with the q10 volume of 31987.171825 mm³.
Neither the plan nor these energy checks certify local stress accuracy.

Use `SCT_LONG_CHAIN=1 cargo test --profile iter --test cap_plan_t2 growth -- --ignored --nocapture`
for 25 holes and 50 fillets. Initial and final inventory:

| Edits | Parents | Homogeneous control points | Native body JSON bytes |
|---|---:|---:|---:|
| 20 | 40 | 392 → 4680 | 54935 → 146421 |
| 50 | 100 | 992 → 11880 | 138305 → 374199 |

Both final bodies admit the temporary plan. Each chain uses a common
radius, two axial stations, and distinct wall selections. Keep the
current propagation policy for this class until comparing different
station counts on the same stock. A fixed number of parents alone is
a poor measure of storage growth.

## Whole-contour history follow-up

Use `cargo test --profile iter --test cap_plan_t2 -- --include-ignored`
and `cargo test --profile iter --lib alternate_corner_plans`.
The original fixed-partition results above remain applicable. The separate
history test starts each residual edit on a fresh copy. Twelve transactions
already worked via section rebuild. The other three now use variant 12.
All fifteen changed the native body, passed span preparation and reproduced
the exact same native JSON after history reload. This covers the 126
individual targets by combining the direct and recovery paths. It is not
a batch of 126 mechanical solves.

### SolidCraft desktop

In a blank XY sketch draw a closed polyline through (0,0), (42,0),
(42,30), (30,30), (30,14), (12,14), (12,30), (0,30) in mm. Add circles
of radius 3 at (21,7) and (36,21) and a rectangle (3,18) to (9,24).
Extrude 14 mm with the native plugin. Select the complete outside top
loop and apply a 0.5 mm fillet. The desktop reported section_rebuild
after native_cap_cell_folds, with 14 changed parents and none retained.

The standard 30 s guest limit interrupted this edit. For this isolated
reception, repackage the same staged component using
`scripts/package_solidcraft_plugin.py STAGE DIST --design-ribbon --guest-ms 240000 --fuel 1000000000000`.
Use the desktop launcher's `--plugin-limits` file with
`{"max_deadline_ms":240000,"max_fuel":1000000000000}`.
This does not change the default package. The minimum budget is unknown.

Clamp the bottom and load the top with (0,0,-1) MPa. Use E=70000 MPa,
Poisson ratio 0.33, Rust certified polynomial Q2, h0, q8. The desktop
reported 1896 free vector DOFs, energy 0.065615469696 N mm and vertical
reaction 792.451332252 N. The independent loaded area is
972 - 176/2 + 1 - 36 - 18 pi square mm. The study revision matched
the saved fillet. Results opened the generated archive in FieldCraft
with the von Mises field visible.

On a separate fresh extrusion the complete bottom outer loop accepted a
0.5 mm chamfer with the same extended profile and saved as a native
14-parent revision. The two desktop edits were independent.
