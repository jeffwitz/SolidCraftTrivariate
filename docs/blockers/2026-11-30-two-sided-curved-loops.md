# Two-sided curved loops (curved blind pockets, partial-height cuts, curved bosses)

**Kind:** Capability blocker
**Date:** 2026-11-30
**Scope:** `src/curved_skeleton/` (curved sketch sections)

## What works

Curved loops with material on one side only: the outer loop, and full-height
removals (through bores, slots, cut-outs). The collar between the curve and
an offset polygon is built exactly; the polygon planner fills the rest.

## Obstruction

A curved blind pocket has material on both sides of its curve below the
floor. The curve faces are then interfaces between an inner collar (towards
the floor region) and an outer collar, so both collars must split the curve
at the same parameters.

1. **Planner vertices on polygon edges.** The planner inserts vertices on
   loop edges (triangle quadrangulation uses edge midpoints). A vertex on the
   outer offset polygon forces a radial split of the outer collar, hence a
   curve split, hence a split of the inner collar, hence a new vertex on the
   inner offset polygon that the planner did not create: a T-junction.
2. **Connectivity.** Excluding both collars from the planner leaves the floor
   region as an island; the planner refuses disconnected material
   (`sketch_disconnected_material_components`).
3. **Parity.** A quadrilateral mesh of a region has an even number of
   boundary edges. With planner-imposed vertex counts on each offset polygon,
   the inner region may need an odd count, which cannot be repaired locally.

Two other approaches were tried and fail:

- *Snapping planner cells onto the curves* (chord skeleton, then exact curved
  sides): planner cells next to chords are often thinner than the arc
  sagitta, and cells with two boundary sides at a tangent joint get a
  straight corner (zero Jacobian). Laplacian smoothing pulls interior
  vertices into convex holes. Refinement does not converge reliably.
- *Inserting an inner quadrilateral in a single cell* repairs tangent corners
  locally but not thin cells.

## Options

1. **Planner with imposed boundary vertices.** Extend the polygon planner to
   accept rational vertices, to treat given edge subdivisions as fixed, and
   never to add vertices on imposed edges; allow several material components
   in one job. Then both collars and both planner regions share one set of
   curve parameters. This is the general fix.
2. **Island mesher for simple floors.** When the region inside the pocket
   collar has no other loop, mesh it directly from the collar vertices (fan
   or ring from a certified kernel), with parity repaired inside the collar
   by a transition cell treated with the inset template. Covers convex and
   star-shaped pockets only.
3. **Retry planner strategies** and accept a curved two-sided loop only when
   the planner places no vertex on its offset polygons. Cheap, partial and
   unpredictable.

## Owner input needed

Choose option 1 (recommended, larger planner change) or option 2 as an
intermediate step.
