# S4.2 reception: typed history, persistence and SolidCraft route

Date: 2026-12-07. Branch `claude/s42-typed-history` (from S4.1 `a1f9262`).
Code commit `261ce03`. Package built by `scripts/headless_plugin/build.sh`
with the shipped limits: wasm `82d92257…`, zip `b78c45f1…`.
Decision: [typed native operations](../../decisions/2026-12-07-typed-native-operations.md).
Scope: a circular through hole in a parent no treatment moved (S4.1 class),
now typed, persisted and reachable from SolidCraft. Not in scope: cuts in
treated parents (S4.3), the D10 fallback for cuts, blind holes.

## Headless SolidCraft (`scripts/headless_plugin/s4.py`, `logs/s4-final.txt`)

Plate 50 x 20 x 8 mm sketched in SolidCraft (outline, periodic spline hole,
square hole), each step a new CLI session on the document saved by the
previous one.

| Step | Result | Time |
|---|---|---|
| 1 native extrusion (ring planner) | 6982.110416 mm³ | 3.3 s |
| 2 fillet 1 mm, spline hole top edge | `native_parent_edit`, 4 parents changed | 4.4 s |
| 3 circle (r 1.5) sketched on the top face, cut | `native_topology_edit`, `local_replacement`, deleted `patch0_layer0`, created 4 parents; removed 56.548668 = pi r² h (56.548668) | 8.8 s |
| 3 undo / redo (same session) | 6919.211635 / 6975.760303 / 6919.211635 | — |
| 4 chamfer 0.25 mm of the new hole | `native_parent_edit` on the 4 new parents only; removed 0.310886 vs Pappus 0.310887 | 9.6 s |
| 5 reopen, fillet replaced 1 -> 0.75 mm | `replaced`, cut and chamfer replayed; volume change -2.820518 = the same replacement on the plate without the hole (independent run 2b) | 10.5 s |
| 6a circle crossing a parent boundary | refused `through_cut_crosses_parent_boundary`, volume unchanged | 3.6 s |
| 6b circle in a parent moved by the fillet | refused `through_cut_parent_treated`, volume unchanged | 7.0 s |

A 1.5 mm fillet of this spline hole is refused on the plain plate as well
(`cap_treatment_offset_approximation_failed`), so the replacement uses
0.75 mm.

## Saved documents (`logs/audit-*.json`)

`scripts/check_native_feature_document.py` on the documents after steps 2,
3, 4, 5 and the GUI document: every revision exists with its digest, the
definition (planner base and typed operations) reproduces the stored body,
and the stored body's STEP equals the displayed import byte for byte.
Operations recorded: `cap_treatment (unchanged)`, `through_cut
(local_replacement)`, `cap_treatment (unchanged)`.

## Desktop GUI (`logs/log-1.json`, `logs/log-2.json`, `../../figures/s4-gui/`)

Isolated instance (own profile, `--new-instance`, control port 47031,
started and stopped by its own PID), driven through the control channel
with the ribbon commands; screenshots by `import -window`.

- Phase 1 (document of step 2): circle sketched on the top face, cut in
  6.0 s (`native_topology_edit`, same parents and volume as headless), undo
  and redo, chamfer of the new hole in 5.4 s, save.
- Real reopen (process stopped and restarted on the saved file).
- Phase 2: fillet replaced 1 -> 0.75 mm in 4.3 s (`replaced`, volume
  6921.721267 = headless), cut in a parent moved by the fillet refused with
  the kernel message, volume unchanged, save. Audit of the saved document
  passes.
- The first GUI attempt failed because the GUI profile's companion folder
  did not hold the sidecars written by the headless runs (message "the
  native sidecar revision … is unavailable in the companion folder; the
  body is unchanged"); copying them fixed it. A document moved between
  profiles needs its companion files (existing D-S3.1 behaviour).

Observations: the hole and its chamfer show no knot lines; parent
interfaces still show as edges on the planar cap (known S3 limit); the
engine is not shown by the window (known S3 limit).

## Identity

The cut is committed as a new import after the sketch (the host cannot edit
an import a sketch is attached to) and the previous body removed; the new
reference is unbound, so the next edit binds it under a new claimed UUID
(`identity = bound`, D-S3.3).

## Validation (`logs/t2.txt`)

On `261ce03` (clean tree, private target directory):

| Command | Result | Time |
|---|---|---|
| `make check` | pass | 675 s |
| `CHECK_PLUGIN=1 make check-integration` | pass (plugin 47 tests) | 67 s |
| narrow: `section_patches` 41, `s4_through_cut` 5, `s4_isolation_witness` 1, `s4_typed_history` 3 | pass | — |

Not run: `make check-published-geometry` and T3 campaigns (no published
geometry or sweep code changed).

## Integration in `main` (2026-12-08)

Rebased on `main` `a2d5788` (S4.1 integrated); T2 rerun on the rebased
revision `b22e9cd` (clean tree, receipts not cached): `make check` pass
(435 s), `CHECK_PLUGIN=1 make check-integration` pass (65 s); `s4_through_cut`
and `s4_typed_history` pass. Fast-forward into `main` on the owner's
authorization (2026-12-08).
