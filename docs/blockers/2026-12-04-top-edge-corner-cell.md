# Top and bottom edges need a vertex structure before G2

Date: 2026-12-04. Kind: Capability (general edge-treatment mission, G2).

## What was tried

1. Reuse of the planar single-corner template (`prepare_t1`) in the vertical
   section of a cap-layer cell, with absolute offsets common to the chain so
   that the fold remains a straight prism along the edge. This works along
   the chain (design note, sections 1-2).
2. The mission's admission restriction for G2: only top edges whose two ends
   are untreated lateral faces.

## Obstruction

Every straight top edge of a planner contour ends at a vertex carrying a
vertical design edge, and preparation folds every vertical edge over the
full height. The material removed near the vertex by a top-edge treatment
and by a vertical-edge treatment intersect for every size (lemma in the
[G2 note](../plans/2026-12-04-top-bottom-edges-design.md), section 3).
With the G2 rejection criterion "no parent outside the treated fold is
modified" and vertical edges remaining admitted, the two folds must share a
parent at the vertex. The current vertical fold parent cannot be it (the
top edge would have q = 1 on it). A vertex template is therefore required
even with untreated ends, and the mission reserves vertex templates to G3,
whose design needs owner validation before code.

## Options

- A. Regular 2×2 corner fold in the vertical fold parent (no singularity,
  coupled edits of that parent).
- B. Collapsed corner (mitre) with a declared singular point or segment.
- C. Admit only top edges that do not end at a prepared vertical fold. On
  the planner corpus this class is empty for polygonal contours.

Details and comparison: [G3 note](../plans/2026-12-04-vertex-junctions-design.md).

## Needed from the owner

The choice of vertex structure (A, B or other), the policy for unequal
fillet radii at a junction, and whether a vertical-edge treatment may
become a coupled edit of the corner parent.
