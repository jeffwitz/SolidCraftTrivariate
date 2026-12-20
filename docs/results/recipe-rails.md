# J0 — original sketch rails, before intersection events

**Pass on this frozen curve cohort. Not a volume test.** [Protocol](recipe-rails-protocol.md)
`7c3c68ea`, [implementation](../../src/analysis_rails.rs) `78db731f`,
[oracle](../../scripts/experiments/recipe_hex/rails.py) `26e6a565`.
[Readback](recipe-rails/checks.json) · [through](recipe-rails/through.jsonl)
· [side](recipe-rails/transverse.jsonl). No loading of the native solid,
its fitted curves, station lists, or a tessellation. Exact here means exact
on the quantized sketch **in the recipe**, not floating host fit points.

| Contour | Source entity | λ | Certified speed ratio upper bound¹ | Charts |
|---|---|---:|---:|---:|
| through | s1#1 | 1 | 3.475 | 1 |
| through | s1#2 | 1 | 3.628 | 1 |
| through | s1#3 | 1 | 3.086 | 1 |
| side | s1#1 | 1 | 3.878 | 1 |
| side | s1#2 | 105/64 | 3.925 | 1 |
| side | s1#3 | 1 | 1.773 | 1 |

¹ Rounded **up**. Separate unit interval per design entity. Five identity
maps and one positive fractional-linear map; no chart splits. A nonidentity
map means the initial enclosure did not pass, **not** that the actual old
speed ratio exceeded four. All six joints fail exact positive collinearity
on this quantization. They remain protected entity boundaries, not inferred
physical creases in the original host model. Equal entity strings in separate
operations are scoped to their respective contour records.

All 16 reserved ellipses pass (64 quadratic charts, one per entity). Original
endpoint-only lower bounds range from 13.5 to 684; every new certified
upper bound is below 1.264. This exercises the clock change, not multi-chart
meshing. On both cohorts the independent binomial oracle checked the exact
rational loci, ordered coverage, speed witnesses and byte-identical repeat.
For degree p on each side, cross-multiplication after clearing the Möbius
denominator has degree at most 2p. The 2p+1 distinct exact evaluations
are an identity test. Speed bounds use a separate closed interval proof
([method](../capabilities/analysis-rails.md)), not the witness samples.

Consequently no microscopic construction station is required **at intake**.
A real intersection, an imposed projection extremum or a treatment could
still force a short interval. This is not a bound on a side wall after
cutting, the condition of a volume Jacobian, or the viability of J3. No
basis or mechanics. No failed historical gate is superseded.

## Replay

```sh
cargo test --locked --offline --release --test analysis_rails
cargo build --locked --offline --release --example recipe_rails
python3 scripts/experiments/recipe_hex/rails.py
git diff --exit-code -- docs/results/recipe-rails/
```
