# Contact relations in polygonal sections (offline prototype)

Kind: Capability experiment, **not** a production planner, qualification or
statistical claim. Based on `931df713`. No changes to design recipes, formats,
saved selections, edge preparation, D4/D8, analysis admission or validation.

## Question and development protocol

Can local contact events suggest **whole authored walls** for good passages?
Can these proposals be combined without blocking completion of the part?
Separate discovery, local eligibility, joint layout and a native reconstruction.
For diagnostic comparisons, keep the full enumeration even when the first
suggestion works. Never train a rule on the misses or hide empty results.

- Use existing `sketch_layer_partition_v1` straight, positive vertical
  extrusion, no guides, booleans, shift, explicit strategy or patch policy.
  Simple CCW stock (3–8 sides, possibly concave), 2–4 pairwise strictly
  separated internal CCW triangular or quadrilateral strictly convex through
  cuts. No straight vertices. Integer mm, absolute coordinates and height
  at most 1024. Input outside this contract is an error, not an empty plan.
- The first list uses two tip contacts with switching incident sides at
  opposite ends of their common interval; a perpendicular strictly interior
  foot with both sides of the opposing strict tip; or parallel opposed walls
  with positive tangential overlap. Retain ties. Require empty witness disks
  against stock and other cuts. This list is a hypothesis, **not** a filter
  on what may be built. Compare against *all* pairs of whole cut sides.
- Reverse both source sides to form a material quad. Require strict convexity,
  no contact with a third cut or the stock boundary, and closed-prism
  spectral condition within `SHARED_MAX_KAPPA` (including axial stretch).
- For h cuts, try connected trees or connected simple unicyclic graphs with
  one bridge per linked pair and no wall reused. Cancel opposed sides. Require
  one positive joint contour and, for one cycle, one negative quadrilateral
  that can be filled. Pair the positive contour cyclically to stock, retaining
  every corner and splitting each stock side uniformly into 1–4 intervals.
  All quads must pass the same closed-span test. No other decomposition is
  searched. Prefer fewer cells then smaller integer ceiling on worst κ₂.
  Record ties and distinguish full placement counts from bridge-set counts.
- Check the independent enumeration by comparing feasible bridge sets,
  placement counts and best scores; check area, exact edge cancellation,
  coverage of source walls, native structure, interfaces and reopening on the
  selected layout. A missed layout remains a miss. No layout is not a proof
  of geometric impossibility. No NURBS parent merging, treatment readiness,
  mechanical or edit-equivalence claim.

Development data only: `scripts/experiments/section_relations/cases.py`,
50 distinct inputs per family plus transformed copies (not extra draws).
The earlier two-triangle plate is a separate named check. Keep negative
controls, blocked and ambiguous pairs, poor maps and unsuccessful completions.
No use of reserved studies, comparison of run times or extrapolation to
new shapes. A generalization claim would need an independent frozen study.

## Exploratory contrast, after the first inspection

Keep the original contact list and comparator intact. A **second**, post-hoc
question: what if every wall incident at a minimum-distance witness is tried,
including ties, without requiring the disk to fit? For each ordered vertex
and opposite closed segment, project and clamp, then require both supporting
half-planes through the pair normal to their separation. A parallel continuum
has endpoint witnesses. This generates candidates, not an admission test.

The [offset counterexample](../../tests/counterexamples/nearest_wall_ring.recipe.json)
was sought outside the development set **to falsify this shortcut**. It is a
valid section; the negative control is the nearest-only search. Keep it out
of aggregate counts. No learned threshold, retuning of cases, scientific
comparison or implied suitability as a pruning rule.

## Post-hoc diagnostic: can the same passages be closed by moving stock sites?

Keep the original uniform experiment and its failures. On **misses only**,
with the same input and full bridge enumeration, try interior sites at
`2/12, 3/12, ..., 10/12` on each stock edge independently, still with at
most four intervals per edge (`--slide`). This includes the original splits.
On remaining misses, allow all ordered subsets of those same sites, without
the per-edge count constraint (`--redistribute`). The ring length stays the
number of joint contour edges. This is a new **diagnostic**, not a change to
an existing body or to the default and not a test of the host's edit policy.
A stock site stays at least 1/6 of its edge from a corner; this is not an
edge-treatment test. Keep all other checks. No extra sample, no claim.

The Rust search coalesces partial placements after each ring edge by the
current boundary location, consumed intervals where limited and integer
peak, counting multiplicities. The offline oracle instead enumerates subsets
of a whole stock edge and combines the peak histograms of successive edges.
Only compare counts **within** a policy. Do not combine search spaces or
replace the original breakdown. Site motion can improve feasibility without
adding cells; the witness is one of possibly many integer-score ties.

## Reproduction

Run in an isolated worktree with a private Cargo target. The two output
subdirectories must not exist. The short check omits `--all` and does not
feed `movable.py`. Both programs require Python 3 with assertions enabled.

```sh
export CARGO_TARGET_DIR="$PWD/target"
cargo build --profile iter --locked --offline --example section_relations
bin="$CARGO_TARGET_DIR/iter/examples/section_relations"
lab=scripts/experiments/section_relations
out=$(mktemp -d "$HOME/solidcraft-artifacts/section-relations-XXXXXX")
python3 -B "$lab/verify.py" "$bin" "$out/uniform" --all
python3 -B "$lab/movable.py" "$bin" "$out/uniform" "$out/motion"
case=tests/counterexamples/nearest_wall_ring.recipe.json
"$bin" "$case" --nearest-only
"$bin" "$case" --native > "$out/body.json"
"$bin" "$case" --step > "$out/section.step"
```

The first argument is a path or `-` for stdin. Select at most one wall
list (`--contacts-only`, `--nearest-only`; default all pairs), one stock
policy (`--slide`, `--redistribute`; default uniform), and one output
(`--native`, `--step`; default diagnostic JSON). The executable does not
switch policies silently. `movable.py` applies the explicit sequence on
misses. `pairs[].key` and `plans[].bridges` are zero-based cut and side
indices `[i, u, j, v]`. Wall labels are `wall/<loop id>/<side index>`.
A report stores cell coordinates as integer multiples of `1/grid` mm;
disk witness coordinates are rational strings in mm. One selected witness
per feasible bridge set, with total placements and ties on the best integer
ceiling. Neither the report nor its switches are a saved job format.
See [observations, independent checks and limits](../reviews/2026-12-23-section-relations/README.md).
