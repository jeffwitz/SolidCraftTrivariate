# Local proximity versus a complete section

Capability review, 23 December 2026. **Offline experiment, not a Claim, not
an integration or T3 receipt.** [Contract and finite search class](../../capabilities/section-relations.md).
The [example](../../../examples/section_relations/main.rs) links the unmodified
`931df713` library. It is not a new recipe family, a production fallback, a
planner choice or part of the compact-corner branch. The separate compact
planner, its mechanical baseline and its treatment checks are not tested here.

## What the pictures mean

Try a block that uses a whole wall on each of two distinct through cuts. The
other two sides will be *interfaces*, not persistent design walls. Try a
connected set of these bridges without using a wall twice. A cycle can enclose
one more quadrilateral of material. Fill the space from the joint contour to
the stock with one cyclic strip. A contact, a locally regular bridge and a
complete layout are three different statements.

| Example | Bridges + centre + strip | Internal interfaces | Upper bound on κ₂ | Method |
|---|---:|---:|---:|---|
| Original plate (outside generator) | 1 + 0 + 6 | 8 | 7 | uniform |
| `cluster-0` | 2 + 0 + 9 | 13 | 16 | slide |
| `row-0` | 2 + 0 + 12 | 16 | 7 | slide |
| `grid-2` | 4 + 1 + 12 | 20 | 5 | uniform |
| `occluded-0` | 2 + 0 + 12 | 16 | 8 | redistribute |
| Offset counterexample (outside generator) | 1 + 0 + 7 | 9 | 26 | uniform |

These are selected examples, not family bounds. One unmerged trilinear
parent per cell; the upper bound is the smallest passing integer for the
worst closed unit cube, not a measured maximum or a solver result. The
plate's 7 cells and 8 interfaces contain exactly 174,990 mm³. Its 9 wall
pairs include 4 minimum-distance ties, one disk suggestion and exactly one
eligible pair. In `occluded-0` the straight A–B joins miss the third cut, but
the bridge **contains** it. Only a whole-region test catches that obstruction.

## Diagnostic counts, including misses

`2d27baa7` fixed ten development generators and the original question before
testing. `0fa20594` added detection and enumeration. `e5e0a212` added the
**post-hoc** minimum-distance comparison and an offset negative control.
`80c8fd16` ran the independent uniform checks. `72ddaf03` reran those checks
with identical reports and native bodies and added **post-hoc** junction
movement on misses. All diagnostics below are local on `72ddaf03` unless
noted. No independent hold-out, timing comparison or new draw. Do not use
these inputs for a generalization claim.

| Uniform stock intervals only | Wall pairs tried | Eligible pairs | Cases with a layout | Cases matching best complete score |
|---|---:|---:|---:|---:|
| Disk suggestions | 835 | 668 | 140 | 123 |
| All minimum-distance ties | 3,578 | 1,508 | 242 | 242 |
| All authored side pairs | 14,650 | 1,508 | 242 | 242 |

Of 500 inputs, 242 have at least one uniform layout (502 feasible bridge
sets, 602 placements). The disk rule finds a worse complete score on 17
inputs. In `grid-0` one disk protrudes past the stock, while the actual
bridge fits. **The distance shortcut also fails** on a deliberately sought
[separate input](../../blockers/2026-12-23-section-local-pruning.md). Neither
rule is sufficient for pruning. The counts measure proposals, not speed.

| Family (50 each) | Uniform | Slide on uniform misses | Redistribute on remaining misses | No layout |
|---|---:|---:|---:|---:|
| Skew triangles | 50 | 0 | 0 | 0 |
| Three triangles | 0 | 36 | 0 | 14 |
| Row | 17 | 33 | 0 | 0 |
| Grid | 50 | 0 | 0 | 0 |
| Unequal | 50 | 0 | 0 | 0 |
| Slit | 1 | 32 | 0 | 17 |
| Stock margin | 24 | 26 | 0 | 0 |
| Central symmetry | 50 | 0 | 0 | 0 |
| Occluded | 0 | 1 | 49 | 0 |
| Notched stock | 0 | 0 | 0 | 50 |
| **First complete search** | **242** | **128** | **49** | **81** |

Keep the 242 uniform successes **unchanged**. On the 258 misses, allow
non-uniform positions at the specified twelfths of each side. On the 130
remaining misses, allow more than four intervals on a side using the same
sites. Do not add these placement spaces together. The 419 successes are
not optima across all policies. Compare the three candidate lists **at the
first successful all-pairs policy for each input** (or the final policy on
failure): the disk list closes 317 cases (300 equal best scores); closest
ties close 419 here. This is not a run of independent fallback policies for
each list. On `cluster-0`, both contact bridges are available from the start;
there are no uniform closures and 624 sliding placements with the same two
bridges, the same nine peripheral cells and no changes to the three cuts.

The 14 remaining clusters have eligible bridges but no full layout in this
class. The 17 slits have no bridge meeting both strict convexity and the
condition limit. The 50 notches have no valid direct bridge across material.
None proves that a section is geometrically impossible. No stock or hole
modification, special case, conditioning exemption or alternative engine.

## Evidence and limits

- Exact integer grid in twelfths of mm, arbitrary-precision rational disk
  witnesses. For a bilinear section the planar derivative A and its determinant
  d are affine. With positive d, each of `||A||_F²/d`, `||A||₂/h` and
  `h ||A||₂/d` is bounded above by its largest vertex value (convex numerator,
  affine positive denominator). The first equals the planar condition plus
  its reciprocal. The other two compare the singular values to height h.
  The result is a closed-span prism test, **not** a sampling rule for curved
  maps. Rust compares integer polynomials, including equality at the bound.
- The [independent Python enumeration](../../../scripts/experiments/section_relations/oracle.py)
  uses point-to-segment minima, separating axes, Gram inequalities, directed
  boundary cancellation and whole-side placement histograms. It agrees on
  eligible pairs, feasible bridge sets, placement counts, integer scores and
  tie counts. The initial checker confused distinct collinear subsegments;
  the short run failed on the offset stock edge. Retained small tests cover
  disjoint, touching, overlapping and crossing segments. No kernel changes
  were needed to fix that checker.
- For every input, compare reports after translation, a quarter turn, scaling
  by three and an integer 3–4–5 similarity with translation. The 2,000 copies
  are invariance checks, not new inputs. Check the named plate and offset
  control separately. Invalid input checks: 13 nonzero exits with empty
  standard output. A valid input with no layout returns an empty list;
  native extraction in that case fails without a partial body.
- Every reported bridge set has one witness checked for exact area, first
  moments, side cancellation, closed source coverage, no unrelated crossings
  and bounded maps. The 419 selected bodies use the kernel determinant,
  incidence, shell, native structure, interface orientation and save/reopen
  checks. The independent audit reads the control nets, knots, source wall
  labels and interface directions. Labels record source loop and side for
  this experiment; they do **not** establish persistent edit lineage.
- Local independent Open Cascade readback on 14 examples: `plate`, `offset`,
  `row-6`, `grid-2`, `grid-0`, `symmetry-38`, `unequal-0`, `margin-10`,
  `skew-3`, `slit-41`, sliding `cluster-0`, `row-0`, `margin-0` and
  redistributed `occluded-0`. Native JSON values agreed on repeat. Raw STEP
  bytes differed in the `FILE_NAME` timestamp only. Every other byte agreed.
  Maximum absolute volume discrepancy from the polygon moments was below
  1.75e-10 mm³, centroid component discrepancy below 5.69e-14 mm. Not a
  surface-by-surface proof or a STEP naming guarantee.
- `rustfmt --edition 2021 --check examples/section_relations/main.rs` and
  `make check-edge-generality` passed. No T3 run, no upstream changes.
  Evidence is local under `~/solidcraft-artifacts/relations-poc-931df713-VFX4Jg/`
  (`suite-80c8fd16`, `suite-72ddaf03`, `slide-72ddaf03`, `v2-72ddaf03.log`,
  `demo/cases.tsv`, `demo/exchange.tsv`, `demo/proximite.html`). The viewer
  displays precomputed witnesses; it is not a live geometry engine.

## Recommended boundary

Use proximity to order *proposals*. Require a complete layout and certify it
before selection; keep other proposals available. First investigate the 14
cluster misses and a decomposition into local groups for obstructed stock.
Do not add another production constructor. Before any integration, re-establish
D4/D8, exact lineage through edits, protected topology, parent factorization,
real treatment capacity, host and mechanical gates, and a fresh full T3 on
the intended candidate. Do not change published references for this trial.
