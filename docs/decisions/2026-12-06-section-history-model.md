# Section history model embedded in host bodies (2026-12-06)

Status: **provisional, pending owner approval.** Applied on branch
`claude/few-patch-sections` under the owner's instruction of 2026-12-06 to
integrate the plugin without further questions; not merged to `main`.

## Context

Owner decision B (`docs/plans/2026-12-05-few-patch-edge-treatments.md`):
a vertical edge treatment rewrites the section contour and the body is
replanned (ring planner, conforming, certified). The plugin must persist
enough to replay, replace and undo treatments after save and reopen.

## Decision

The model embedded in the STEP of a native body built by the ring planner
is a section history:

```json
{"schema": "section_history_v1",
 "base": <sketch_layers_v2 recipe>,
 "treatments": [{"contour": id, "first": id, "second": id,
                 "operation": {"kind": "fillet", "radius_mm": [n, d]}
                            | {"kind": "chamfer", "setback_first_mm": [n, d],
                               "setback_second_mm": [n, d]}}]}
```

- Treatments name their corner by the persistent ids of the two sketch
  entities meeting there; replay is from the base, in order.
- The body is never stored: it is rebuilt and its split-edge STEP must
  equal (DATA section) the host import before any edit (operand check).
- A treated profile entity carries `corner_treatment: {between,
  operation}` in the replayed recipe (explicit lineage; ids are never
  interpreted).
- Host picks: an edge is named by its two host faces, whose ordinals are
  the split-edge STEP face order; the faces' design regions give the
  sketch entities. The resolved corner is verified geometrically: the
  edge is vertical and its endpoints lie on the exact corner within
  `tolerance::host_match(QUANTUM)` (the host reports no tessellation
  tolerance; vertical edges are exact segments between STEP vertices
  written with 17 significant digits).
- Undo and redo are the host's timeline undo of the import feature edit.
- No compatibility layer: other schemas are refused by this path.

## Plugin routing

- `build-recipe` takes `planner: rings | legacy` (default `rings`). With
  `rings`, a `sketch_layers_v2` recipe with a sharp rim becomes a section
  history; when the ring planner refuses, the legacy builder runs and the
  reply carries `planner: legacy` and `ring_planner_refusal`.
- `legacy` keeps the embedded-operand path, which alone supports cap and
  rim treatments (horizontal edges), face extrusions and through-cuts on
  treated bodies; `scripts/check_solidcraft_embedded_edges.py` pins it.
- Fillet and chamfer on a section-history body: one vertical edge per
  call; a new corner adds a treatment, a contact edge of a treatment
  replaces it (later treatments replayed); refusals leave the feature
  unchanged.
- The native-only publication policy (`commands::verify_solid`) accepts a
  section history when its rebuilt split-edge STEP equals the published
  STEP data.

## Validated in SolidCraft (2026-12-06, MCP, package from this branch)

| Step | Volume (mm^3) | Expected |
|---|---|---|
| gen03 L (40x14 + 14x22, h 6) | 5208 | 868 x 6 |
| fillet r 1 at (40, 14) | 5206.712389 | - (1 - pi/4) r^2 h |
| chamfer 1 at reentrant (14, 14) | 5209.712389 | + 0.5 x 1 x 1 x 6 |
| replace fillet by r 2 (chamfer replayed) | 5205.849556 | 5208 - 5.150444 + 3 |
| undo / redo | 5209.712389 / 5205.849556 | previous states |
| after undo: chamfer 2 at (0, 36) | 5197.712389 | - 12 |
| save, reopen, fillet r 1.5 at (0, 0) | 5194.815264 | - 2.897125 |
| oversize fillet r 50 | unchanged, `section_treatment_size_exceeds_edge` | refusal |
| cap edge picked | `section_pick_not_a_wall` | refusal |
| gen19 fillet r 0.5 at hole corner (31, 7) | 6485.805329 -> 6486.234533 | + 0.429204 |
| gen17 fillet r 0.5 at reentrant (56, 36) near the holes | 37234.831974 -> 37235.475779 | + 0.643806 |

Every body: one closed solid. The host reports "faces turned over" for
every `same_sense = false` face of all exports (also the legacy ones,
known since 2026-11-25); the split faces point out of the material
(`split_faces_point_out_of_the_material`).

## Sketch extrusions (2026-12-06, after owner report)

Owner report: a fillet on a body extruded from a sketch (rectangle with
half-millimetre corners, periodic cubic spline hole) was refused with
`LineageUnavailable`: the extrusion went through the legacy builder,
whose model has no entity ids. Now:

- `extrude` (new body from an origin XY sketch) and
  `extrude-active-sketch` build a `sketch_layers_v2` recipe from the
  sketch spans, each entity named by its SolidCraft curve id
  (`section_patches::section_recipe_from_spans`,
  `solidcraft_polygon::source_sketch_recipe`), then a section history;
  the legacy builders run only when the ring planner refuses, with the
  refusal in the reply.
- Curved polynomial spans are a certified approximation (AGENTS §4):
  controls on the dyadic grid 2^-10 mm, deviation at most
  sqrt(2) 2^-11 mm = 0.69 um < APPROX (convex hull bound); straight and
  rational spans are quantized at QUANTUM. Nanometre denominators on a
  spline overflowed the integer parent nets once conforming knots
  restricted the curve.
- Vertex treatments work on off-grid corners (computed in coordinates
  scaled by the corner denominator, weights scaled back). A per-control
  normalization in that step turned rational arcs into parabolas; the
  test `corpus_fillet_profiles_are_exact_circles` (exact circle through
  five points of every corpus fillet) now holds it.
- Ring variants: a last group with ring cuts arriving at short dyadic
  parameters of the hole; `native_body` takes the first variant that is
  certified and whose parents build; outward rings halve hole pieces to
  four points.

Validated in SolidCraft on a copy of the owner's design: extrusion
17362.558662 mm^3 (host native extrusion 17362.570278, mean wall gap
0.02 um); fillet r 2 at (-17, -12.5): -10.300888 = (1 - pi/4) 4 x 12;
chamfer 3 at (38.5, 17): -54. Sweep 684/684.

## Cap contour treatments (2026-12-06, after owner report)

Owner report: the edges of the contour of a horizontal face were refused
("Select one vertical edge"). Now a fillet or chamfer of every edge of one
contour on the top or bottom cap is a native construction
(`section_patches::caps`, history field `caps`):

- one extra layer of the treatment height next to the cap; in it the
  section is the contour offset into the material by delta(t) (linear for a
  chamfer, exact rational quarter circle for a fillet), with the plan's
  layout and knots: straight pieces move by their exact unit normals
  (mitered at vertices, where the treatment surfaces of two edges meet),
  arcs concentrically (toroidal blend around a rounded vertical edge), cut
  ends with the contour;
- certificate: the planar Jacobian of every section N0 + s (Na - N0),
  s in [0, 1], is proved positive by an exact Bernstein certificate in
  (u, v, s) (zero admitted only at a D4 patch corner); the height is
  monotone, so the layer is regular except, for a fillet, on the treated
  cap face (order one zero of the height derivative: recorded singular
  set, AGENTS §5; analysis admissibility not qualified);
- refusals: spline contours (no rational offset), edges without a rational
  unit normal, offsets reaching an arc centre, sizes beyond the height,
  partial contours (the plugin asks for every edge of the contour).

Validated: volumes against the mitered-offset oracle (sharp L outline,
reentrant vertex, rounded vertical edge, both caps), rigid motions and
rescaling; in SolidCraft on the owner's sketch, fillet r 2 of the top outer
contour: 17219.697264 mm^3 = 17362.558662 - 142.861392 (oracle), closed
body, no host repair.

## Spline cap contours (2026-12-06)

Curved contour pieces that are neither straight nor circular are offset by
a certified approximation (`section_patches::offset_fit`, AGENTS §4): the
unit normal along each part is replaced by a polynomial direction with
dyadic coefficients, end values equal to the rounded node normals shared
by neighbouring parts and cuts, and the bound |d - n| <= APPROX / a is
proved by exact Bernstein inequalities (tangential and normal components).
The treated faces record `offset_approximation {method:
certified_normal_fit, bound_mm: APPROX}`. Validated on a convex spline hole
against Steiner's formula (1e-3 mm^3).

The owner's sketch (spline hole turning about 150 degrees per span) first
overflowed the native i64 parent format. Following the earlier legacy
strategy (small on-grid data, `edge_ops::offset_compact`), two sources of
large denominators were removed: treated curve parts are split at the
patch knots inside them before offsetting (no high-degree restriction at
non-dyadic knots), and joints involving a curve use the miter rounded to
the normal grid (the exact miter carried the non-dyadic factor
1 + n1 . n2 of nearly parallel rounded normals). The owner's hole rim
fillet r 1 then builds: removed volume 10.975142 mm^3 against 10.974998
for SolidCraft's own fillet of its own extrusion (mean gap 0.002 um).
Remaining explicit refusal if the format is still exceeded
(`cap_treatment_offset_exceeds_native_integers`).

## Embedded cap treatments, first step (2026-12-06, in progress)

Cap treatments no longer add a global level: the parents of the cap layer
keep their identities and count; each gets a w knot at the treatment
height (degree 2 in w for a fillet), the treatment span is the deformed
section, the treated wall region is split into wall and treatment surface.
Measured on the owner's spline hole (parents / Bézier spans / controls):
plain 4 / 5 / 68; fillet r 1: 4 / 10 / 380, same ids, 4 parents changed;
radius 2: 4 / 10 / 430, same ids, 4 changed.

Not yet meeting the embedded criteria of the review:
- parents outside the treatment support are changed (w knot, and for a
  fillet the rational w parametrization shared by the whole layer for
  exact interfaces): geometry unchanged, representation not byte-identical;
- the operation still rebuilds from the recipe and the plan (the stored
  body is not the operator's input);
- a top and a bottom treatment in the same layer are refused
  (`cap_treatment_mixed_operations_on_one_cap`), a regression from the
  global-layer version.

## Native embedded cap operator, first qualified class (2026-12-06)

`section_patches::edit_cap(body, NativeCapSelection { wall_feature, upper },
operation)` edits an existing `NurbsBody` without the recipe or the planner
(`native_cap.rs`): support detected from the body (parents carrying the
treated walls or a boundary node on the treated contour), displacement and
height localization fixed on each support parent's sides and extended by
Coons into the received parent, map
`(X q + Dx p, Y q + Dy p, W q z_l + S (h - q z_l), W q)` in the treatment
span, every Bézier cell certified by the exact 3D Bernstein certificate
`jacobian3` (zeros only on declared rails: fillet contact rail, vertical
rails over flat section corners), wall regions split into wall and
treatment surface with recorded contact rails, then the body's exact
interface validation.

Acceptance (two square holes, built once, passed through the codec, a
parent of the other hole pre-refined by an exact knot insertion), fillet r 1
on the top of the first hole: input 8 parents / 10 spans / 72 controls;
changed: the 4 parents of the first hole; unchanged byte-identical: the 4
parents of the other hole (refinement kept); 2 protected interfaces; 10
cells certified; volume equal to the mitered offset oracle. Same for a top
chamfer and a bottom fillet, and in four poses (quarter turns,
translations, scale 2). A refused request leaves the input unchanged.

Composition on native results: the operator edits the free span of each
support parent (the w span next to the requested cap, still a linear
extrusion after exact degree elevation); earlier spans are copied exactly,
only the new span's cells are certified, wall regions are split inside the
free span. Test: top fillet, then (after the codec) bottom chamfer of the
same hole on the first result: volume equal to the sum of both oracles,
parents outside the support byte-identical, both treatment surfaces
declared; a second treatment of the same cap is refused (no free span).

First qualified class: straight treated pieces with rational unit normals,
support parents whose free span is a linear extrusion with constant planar
weight. Next: replacement (restore the native state before the treatment,
replay later native edits), arcs and certified spline offsets, persistence
of the native body in the plugin and its routing.

## Several operations on one cap face (2026-12-06)

Contours of one cap face may carry different treatments (for example a
fillet on a hole and a chamfer on the outline). The treatments of one cap
side share a height law (`cap_parent::side_spans`): the fillet's rational
law where a fillet acts, linear elsewhere, with spans broken at each
treatment's height. A chamfer is linear in height, so in the fillet's law
its displacement numerator is `a (h - z_s q) / b`: exact. The planar
sections of one side are certified jointly over the box of offset
fractions (`jacobian::certify_families`, conservative). Refused
explicitly: fillets of different sizes on one cap
(`cap_treatment_unequal_fillets_on_one_cap`) and a chamfer shorter than
the fillet of its cap (`cap_treatment_chamfer_shorter_than_fillet_on_one_cap`):
both need a knot at an irrational parameter of the fillet's law, or the
localized height map of the native operator.

## Needed from the owner

Approval of the schema, of `planner: rings` as the default of
`build-recipe`, and of the scope (vertical edges only on ring bodies).
