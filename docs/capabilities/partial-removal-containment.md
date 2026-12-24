# Capability · Strict containment of partial section cuts

The native section planner accepts a partial-depth removal only when its
entire closed planar footprint is certified strictly inside the original
stock outline. Partial means an interval other than the full stock height,
including a groove between two interior planes. This is a prerequisite for
the arrangement, not a proof of the complete Boolean result.

Use the curved skeleton's exact rational separation and endpoint-polygon
nesting proof on a copy of the stock and one cut at a time. This preserves
the original spans and avoids imposing a disjointness rule on different
operations or depths. Refuse touching, crossing, outside or unproved
footprints with `section_partial_cut_not_certified_inside_stock`, including
on the stored-body fast path. Inputs are exact on the quantized data.
No clipping, new tolerance, change of layout order or new regularity mode.
Through cuts and additions retain their existing rules. The check does not
establish map regularity, analysis admissibility or clearance from earlier
cuts. A refused revision remains unmodified on disk.

## Regression scope

`tests/partial_removals.rs` exercises the five supplied cases under
similarities, one previously accepted stored feature, and 50 seeded interior
pockets with contact controls. The original full-side example removes
25 × 40 × 6 mm³ from 60 × 40 × 12 mm³. Its saved body held 14,400 mm³
instead of 22,800 mm³. A valid digest and successful replay did not establish
coverage. The plugin's `build-recipe` command reaches this constructor for
sharp section recipes with the ring planner. Desktop behavior remains untested.

Run the focused checks from the repository root.

```sh
cargo test --profile iter --offline --locked --test partial_removals
cargo test --profile iter --offline --locked --test section_patches -- native_features_persist_and_resume_native_edits reopened_histories_replay_the_certified_body_exactly
```
