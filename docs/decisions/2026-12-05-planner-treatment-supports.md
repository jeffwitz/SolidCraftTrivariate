# Decision: plan treatment supports before partitioning the rest

Kind: owner decision (relayed from the second external review and accepted
by the owner on 2026-12-05). Status: **approved; implemented for convex
outline corners** (`src/sketch_corner_supports.rs`, `main` since `0a3f30c`).

## Decision

The section planner reserves the supports needed by fillets and chamfers
before it partitions the remaining domain. The room a treatment needs
constrains the partition; automatic subdivisions are built around it.

| Element | Rule |
|---|---|
| Physical boundaries, holes, functional surfaces | Kept exactly; no merge by mere proximity |
| Design identities and existing operations | Kept, or explicit lineage for a necessary local reconstruction |
| Guides imposed by the user | Kept as constraints; not confused with automatic guides |
| Automatic bridges, diagonals and junctions | May be removed, moved or replaced in the replanned region |
| Internal nodes and subdivisions | May change, with exact interface comparison and certified coverage |

- Auxiliary rational points are allowed in the constructions.
- Treatment capacity is an admissibility condition of a candidate before
  the block count; analysis cost does not decide the partition.
- A treatment support keeps its fold topology and useful dimensions while
  the rest is filled; automatic guides join its envelope.
- Fixture coordinates never enter production; sizes come from the edge
  geometry, the obstacles and a construction margin.

For edits to existing dimensions, [U0-E](2026-12-21-deform-before-repartition.md)
qualifies the freedom to reorganize automatic constructions: move them
within the existing connectivity first. Do not equate automatic guides
with permission to change incidence.

## Current implementation and limits

See [P3 note, section 7](../plans/2026-12-05-p3-fold-allocation.md) and
[capability](../capabilities/planner-corner-supports.md). Convex outline
corners only; capacity is an improvement with fallback, not yet a
guarantee; a full-width automatic bridge of a nearby contour can still
reduce a support.
