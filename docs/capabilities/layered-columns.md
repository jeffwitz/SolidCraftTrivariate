# Capability · Material columns at physical heights

Use `section_patches::columns::layered_section` explicitly. Construction
reads only the history in its sketch frame. The ordinary planner, replay,
host and STEP exporter keep their existing admission rules. No new family
or stored feature. The result is a native body, its P1 reports in column
order and a count of the new interface rectangles.

## Admitted histories

- Start from one simple stock loop extruded from zero to H. Use the existing
  polygon and NURBS records of `sketch_layers_v2` with unique operation,
  loop and source identities. Work exactly on quantized inputs. This entry
  alone also accepts additions over [H, b] for b > H. For removals in [0, H]
  these effects commute on open height intervals. Sort this class by operation
  ID for deterministic output. A [through cut across a raised level](transverse-contours.md)
  extends to the new top and uses the original operation order.
- Use the [material overlay](planar-overlay.md) for transverse intersections and allow through removals inside a raised level.
- Require the common exact homotopy certificate for disjoint boundaries
  before computing nesting on endpoint polygons. Each child loop removes
  its footprint from the parent cell, regardless of occupancy. Classify
  each cell on all height bands of its containing operations. Keep one
  uninterrupted interval of material, or omit an empty cell. An occupied
  child requires an occupied parent and positive height overlap.
- A separate clipping predicate accepts a single polygonal removal with
  strictly convex stock and cutter. One cutter edge separates stock vertices
  strictly, and every other cutter half-plane strictly contains the stock.
  Intersect both stock edges exactly and retain source subintervals on both
  sides. Never substitute a full-footprint cut for a crossing.
- Refuse ambiguous identities, unresolved contact or crossing, unsupported
  height intervals, isolated material, gaps, unproved charts, P1 limits,
  storage overflow and failed incidence or native audits. No mutation on
  refusal. No new geometry tolerance.

## Coverage, regularity and analysis

Plan each occupied cell at its own height with [P1](section-refinement.md).
Translate its homogeneous net exactly. Common walls retain the original
source span and oriented parameter clock. Check every expected source span,
both sides' complete coverage without overlap, and the actual shared height.
Restrict face regions by affine pullback on both coordinates. Leave the
exposed remainders as design walls. No neighboring volume needs a propagated
knot. Verify native coverage, opposing traces, span count and the closed-span
physical bound on the assembled body. Level C carries the P1 cost warning.

This certifies geometry for the admitted class. Displacement trace inclusion,
elimination through edges and vertices, quadrature and loaded convergence on
these assemblies are open under the [local strong continuity contract](../reviews/2026-12-24-corpus25/README.md#local-strong-continuity).
There is no new solver path or weak coupling.

## Reproduction on known development data

Run the [corpus preparation](../reviews/2026-12-24-corpus25/README.md) once.
Use the same Python environment with FreeCAD. Use a fresh output directory.

```sh
cargo test --profile iter --offline --locked --test layered_columns --test partial_removals --test concave_boundary --test regular_sections --test section_refinement -j6
cargo build --offline --locked --profile iter --example layered_section -j6
python3 scripts/check_layered_columns.py /tmp/sct-corpus25-run/corpus25 target/iter/examples/layered_section /tmp/sct-columns-run
```

The Rust tests check analytic volume and interior points on 50 seeded line
splits and 50 seeded circular columns, nested removals, similarities and
near misses. The script runs the pinned translator for raised histories
with an extended encoding interval, then restores the stock height before
planning. It checks the original and a translated, rotated, doubled copy
against the independent FreeCAD STEP after placement. Each must give one
valid solid, no measured missing or extra volume and relative error below
1e-6 for both extracted-span quadrature and STEP volume. Reverse multi-operation
lists and require identical serialized bodies. The tolerance belongs only
to the development comparison. No held-out or mechanical result follows.
