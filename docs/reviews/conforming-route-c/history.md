# Editing a native history after conforming analysis

The regression starts with an 8 mm native rectangular extrusion, a circular
blind pocket and an opening fillet of radius 1/16 mm. The certified Rust
polynomial Q2/C0 solver builds 13 temporary cells from five geometric
parents. It fixes the start face and loads the end face with traction
(0.25, 0, 1) MPa at q4. Quadrature order here serves functional regression.

After the solve, the native editor adds a transverse rectangular pocket
with the certified crossing constructor. The second solve reads the new
revision. Each solve returns positive strain energy and preserves the
entire serialized feature and its revision digest. Reopening the second
revision and changing the earlier opening fillet to 1/32 mm replays the
transverse cut. The result is byte-identical to independently changing
the opening before appending the transverse cut.

```sh
cargo test --locked --offline --profile iter --test transverse_profile_cut analysis_on_native_history_preserves_subsequent_cuts_and_treatment_replay -- --exact
```

Kernel under test: `516d2795aa234f38f0be313a359a858f87f5c315`.

On the planner-built connected L stock, a separate regression appends a
fourth history operation after the crossing: a through bore of radius
0.5 mm centered at (12.5, 2.5) on the opposite arm. All parents of the
crossed arm remain identical to their previous definitions, and full replay
reproduces the edited body. This second check exercises an additional
local operation, distinct from replacing an operation earlier in the history.

```sh
cargo test --locked --offline --profile iter --test transverse_profile_cut crossing_on_a_planner_built_l_stock_preserves_its_external_neighbor -- --exact
```
