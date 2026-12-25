# Explicit source clock normalization

Call `columns::normalize_clocks` on a column history to obtain a separate
recipe and the maps from its span parameters back to the original.
The offline example accepts `--aligned-clocks` and emits
`<stem>.normalized.json` and `<stem>.clocks.txt` alongside the body and
STEP. Use the normalized copy with `--aligned` to replay the same body.
Never replay the new source intervals against the old history or its
locks. No implicit normalization in fixed-clock alignment, bounded
construction, host intake or stored replay.

## Domain and proof

Consider an even closed chain of primitive rational quadratic Bézier
spans with positive weights. Interior knots within an entity must have
multiplicity two. Skip corner treatments. Let r be the final weight
divided by the initial weight of a span. Only act when the products of
r over odd and even indices agree and differ from one. Otherwise retain
the original loop. This predicate needs neither circle recognition nor
a particular number of entities.

On odd zero-based spans set λ = 1/r. Multiply homogeneous control i by
λ^i using the shared exact clock operator. This represents the old curve
at local t = λs / (1 − s + λs), times a positive homogeneous factor.
It fixes both endpoints, preserves orientation, and changes r to 1/r.
The new cycle product is exactly one. Record each nonidentity map with
its operation, entity, source span and original knot interval. Apply
constant homogeneous scales to join successive nets within an entity.
Re-encode exactly, preserving knots and identities. Reject invalid
input, discontinuity, nonpositive weights and integer overflow.

Alignment still rejects unresolved cycles and retains the standard
orientation, material, positive Jacobian, P1 and interface checks.
There is no approximation budget. Parametrization affects the analysis
space. This operation does not qualify a field or enforce proportional
weights between distinct columns.

## Reproduction

```sh
cargo test --profile iter --offline --locked --test column_clocks
cargo build --profile iter --offline --locked --example layered_section
python3 scripts/check_external_overlay.py target/iter/examples/layered_section /tmp/overlay-check
```

The Rust tests check both public clock encodings, refusals and 50 seeded
histories with nonuniform knot intervals, rigid transformations and scale
changes. Check the parameter identities by polynomial unisolvence, the
volume analytically and the internal denominators on native knot grids.
A separate history combines an ellipse and a circle in different loops.

The last command needs a fresh output directory, SolidCraft CLI and
Python with FreeCAD and Part available. It runs both sets of seven public inputs
and their transformed copies. Use the unchanged SolidCraft STEP for exact
modes. In bounded mode check displacement first, compare both directed
material differences to the displaced FreeCAD construction and report
the volume change relative to the nominal host separately.
