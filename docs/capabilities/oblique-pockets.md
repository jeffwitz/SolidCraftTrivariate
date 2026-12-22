# Capability: ordered oblique blind pockets

[Owner decision](../decisions/2026-12-22-ordered-oblique-pockets.md).
`oblique_blind_pockets_v1` stays a block experiment. Its input, including
all geometric fields, is authoritative. Rust callers pass `&Json` to
`build_oblique_blind_pockets` or `certify_oblique_pockets`, and the same
recipe followed by the proposed blocks to `audit_oblique_blind_pockets`.
No argument-free default. The CLI still uses `build`, `audit` and
`export-step` with the [existing recipe](../../tests/references/oblique_blind_pockets.recipe.json).

## Input and refusal boundary

- Exact decimal dimensions or rational pairs with positive denominator.
  Local `stock_bounds_xyz_mm` gives three strictly increasing intervals;
  `sketch_plane` is `z=` followed by its numeric top. Optional `frame` is
  the same right-handed orthonormal placement as for [station recipes](station-recipes.md),
  default identity. Uniform scale acts on lengths and points, not directions.
  Optional `scope` has the three text annotations shown in the example; none
  selects a builder. Unknown fields refuse.
- Common internal x footprint. Profile A has two or more consecutive
  clamped quadratic polynomial graph spans with constant positive homogeneous
  weight per span, affine increasing x, positive parameter intervals,
  simple internal knots, C1 and **not** C2 at every join. The input lists
  quadratic Bézier coefficients per interval. Profile B is a rectangle.
  Their common positive width is A's upper offset and B's y extent. Both
  have corner order G0; distinct nonblank profile IDs bind the ordered tools.
- At depth `t`, A starts at `f(x) + a t`, B at `b + c t`. Directions are
  `(0,a,-1)` and `(0,c,-1)` with `a > c`; A is deeper than B and both
  stop strictly inside the stock. For each coefficient `F` of `f`, require
  `0 < b-F < width` and `0 < (b-F)/(a-c) < depth_B`. Demand strict
  wall and separator ordering inside stock at every event, including the
  continuation of B down to A's floor. Thus the intervals overlap, exchange
  order once, and do not separate below the crossing before B stops. This
  coefficient condition is **sufficient**, not a maximality claim.
- Refuse unmatched ends or widths, reversed order, tangent or missing
  crossings, through cuts, smooth periodic profiles, nonconstant rational
  weights, malformed continuity data, failed exact narrowing, exceeded
  shared cell budget or missing closed-domain proof. No alternate routing,
  sampling tolerance or approximate output.

## Construction and checks

Use `t = 0`, the crossing graph, the two floor depths and the stock base
in order. All event graphs use affine combinations of the same Bernstein
controls. Across the two side wings, x runs from stock to footprint, with
wall values fixed at the footprint end. Interpolate the wing separators to
the two exposed shallow-floor breakpoints. Below the deep floor, retain the
same y subdivision. Only material bands are present between the wings.
Thus x increases, depth increases and y increases on every chart; each
fixed x and depth covers the complement of the two cutter intervals exactly
once in its interior. Endpoint coefficient inequalities and linearity in
the other two directions suffice throughout the closed profile spans.

Each whole `[2,1,1]` chart also requires a strict positive spatial Jacobian
certificate. Match complete faces exactly against independently predicted
material adjacency. The `sources` map of `CertifiedPockets` binds only
exterior pieces: stock sides, profile-specific lower/upper walls and floors,
and footprint ends. An end of a shared swept opening binds the ordered union
of the two IDs, not an arbitrary single owner selected by a sample. Below
B's floor it binds only A. No internal separator becomes a selection.
Preserve the persisted v1 piece handles. Reopening derives bindings from the
saved recipe and compares the entire rebuilt model. No κ₂, mechanics,
editor, general solid Boolean or U0 retirement claim.

## Regression controls

`cargo test --release --locked --offline --test oblique_pockets` includes
50 seeded graphs with nonuniform knot and curvature changes, transformed
copies (rotation, translation, scale), both named depths and near misses.
The independent integral uses continuous cutter inequalities and stock
moments. Compare every transformed coefficient, all owner bindings, face
matches, and refusals on malformed designs, loss of a crossing or changed
replay. Test atomic CLI failure against an existing output. The original
depth-eight rejection remains in the history before the [decision](../blockers/2026-12-22-oblique-pocket-admission.md).
Set `STATION_OCCT` and private `STATION_OUT` for external STEP volume and
centroid checks on six generated and transformed models. These engineering
checks are not new scientific draws.
