# Blocker: retaining axial spans when a station extrusion is edited

**Resolved by owner approval of [option 1](../decisions/2026-12-22-retained-station-grid.md).**
The observation below remains historical. Use the same commands with
`--retained` on the Python command for the new ten-edit control; use the
original production revision for the historical eight-edit control.

**Capability · 2026-12-22 · decision on replay policy requested.**
Offline review on `6e86204a`. No change to admission, production code,
canonical volumes, tolerances, solver, host, or frozen measurements.
This blocks a broader edit range and U0 retirement, **not** evaluation
of the conservative construction already under qualification.

## Observation

Apply `NativeFeature::edit_station` to each of the ten historical
[through-section probes](../reviews/2026-12-22-consolidation/README.md#through-section-recovery-check),
increasing **only** `law.length` by 1 mm. Preserve the section's own through
extents. Eight succeed. The saved/reopened results match the complete
axial deformation exactly up to one scale per parent. The check includes
91 lateral pieces (49 straight, 42 NURBS), OCCT validity and moments,
rejection of stale revision references and exact return to the original
and edited revisions. All ten reject an unrelated operation ID, zero
length and negative length without changing their bytes. This is native
replay, **not** a SolidCraft undo/redo or host selection test.

Two requests correctly refuse atomically under the existing
[station recipe contract](../capabilities/station-recipes.md):

| Authored section | Length (mm) | Parents | Old → fresh axial spans per parent | Old grid: closed cells checked |
|---|---:|---:|---:|---:|
| `tests/references/nurbs_profile_lineage_v2.recipe.json` | 2 → 3 | 16 | 6 → 10 | 96 |
| `tests/regressions/three_edge_replay/plate.json` | 10 → 11 | 17 | 2 → 3 | 46 |

A separate insertion at the requested length produces a certified volume
with unchanged parent IDs, degrees, transverse grids, interfaces, design
regions and embedded edges. It is **not** substituted for the refused edit.
`rigid::partition` minimizes a bound at the new length, `store::Rail::new`
uses this new count, and `edit_station` rejects the changed shape and
knots. It would be wrong to turn off that check: the fine partition would
have changed without a necessity under [U0-E](../decisions/2026-12-21-deform-before-repartition.md).

## Why a different partition is not geometrically necessary here

For these straight, identity-frame witnesses the old grid maps each axial
column with constant weight, unchanged transverse position and linear
height. A common positive axial scaling preserves material and interfaces.
The offline [independent check](../reviews/2026-12-22-construction-routes/fixed_grid.py)
verifies this form, full knot multiplicities, the scaled `i64` storage
range, and strict regularity at the requested height **without writing a
replacement body**. With `B = W² J_plane`, `D = det B`, `F = ||B||²_F`,
`v = new_length / old_span_count` and `K = 50`, it checks strictly positive
Bernstein coefficients on each closed unit span of

```
D,  (K² + 1) D − K F,  K² v² W⁴ − F,  K² D² − v² W⁴ F.
```

Indeed `F/D = κ₂(B) + 1/κ₂(B)`. The last two tests bound the ratios to
and from the orthogonal axial derivative by the Frobenius norms of the
planar map and its inverse. Thus the original grid would still give
κ₂ < 50. A reversing map and two extreme axial speeds fail the control.
None of this grants solver admission or makes the refused file a result.

## Decision requested

`read_station` rebuilds from the full definition and compares every field
of the decoded revision. `definition_body` uses that same deterministic
planner. The same final recipe can be reached from different grids. It
cannot select both using only its final dimensions. Inferring a count from
the stored body would let materialized data steer its own audit. The sketch
height encodes removals and is not the extrusion length or a policy field.

1. **Recommended:** authorize an explicit retained axial subdivision policy
   for edited straight stations, as an audited input to the full design
   replay. Require the previous grid, unchanged owners, interfaces and
   fine structure, full material and quality checks, storage bounds, and
   atomic refusal otherwise. Specify the policy's persistence and impact
   on recipe-only reproduction before changing the contract. Do not trust a
   count obtained from an unverified output. No automatic repartition.
2. Keep the current deterministic planner and these documented refusals.
   Do not retire a competing editor that supports those changes.

## Reproduction

Use a clean worktree containing the review tools, with the same production
sources as `6e86204a`. Python with NumPy and SciPy is used only for offline
oracles. Set `STATION_OCCT` to the [reader](../reviews/2026-12-22-consolidation/README.md#through-section-recovery-check).
Run with assertions enabled. [Driver](../reviews/2026-12-22-construction-routes/height_edits.py)
and [public Rust API probe](../reviews/2026-12-22-construction-routes/height_probe.rs):

```sh
export CARGO_TARGET_DIR="$PWD/target"
review=docs/reviews/2026-12-22-construction-routes
cargo build --profile iter --locked --offline --lib --bin solidcraft-trivariate
rustc --edition 2021 --extern solidcraft_trivariate="$CARGO_TARGET_DIR/iter/libsolidcraft_trivariate.rlib" \
  -L dependency="$CARGO_TARGET_DIR/iter/deps" "$review/height_probe.rs" -o "$CARGO_TARGET_DIR/height-probe"
python3 -B "$review/height_edits.py" "$CARGO_TARGET_DIR/iter/solidcraft-trivariate" \
  "$STATION_OCCT" "$CARGO_TARGET_DIR/height-probe"
```

These are historical controls. The observation counts belong to this
review; no new random draw, performance estimate or U0 qualification.
