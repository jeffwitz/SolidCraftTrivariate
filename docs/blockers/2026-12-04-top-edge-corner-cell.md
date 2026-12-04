# Top and bottom edges need a vertex structure before G2

Date: 2026-12-04 (revised after the external audit the same day).
Kind: Capability (general edge-treatment mission, G2).
Resumption entry point: [resumption guide](../plans/2026-12-04-hard-problems-handoff.md).

## What was tried

1. Reuse of the planar single-corner template (`prepare_t1`) in the vertical
   section of a cap-layer cell, with distances common to the chain so that
   the fold remains a prism along the edge. This works along the chain
   ([G2 note](../plans/2026-12-04-top-bottom-edges-design.md), sections 1-2).
2. The mission's admission restriction for G2: only cap edges whose two
   ends are untreated lateral faces.

## Obstruction (convex vertices; revised after the second review)

Every straight cap edge of a planner contour ends at a vertex carrying a
vertical design edge, and preparation folds every vertical edge over the
full height. At a **convex** vertex, the material removed near the vertex by
a cap-edge treatment and by a vertical-edge treatment has a common interior
for every size (lemma, G2 note section 3). With "no parent outside the
treated fold is modified" and vertical edges remaining admitted, the two
folds must share a parent there, and the current two-cell vertical fold
cannot be it. A vertex structure is therefore required even with untreated
ends.

At a **reentrant** vertex the reentrant vertical treatment adds material
outside the body while the cap treatment removes material inside it: the
volumes do not overlap, and the need for a shared parent there is not
proved (G2 note section 3).

This is a decision blocker, not a mathematical impossibility: the audit
gives an explicit regular prepared map for the shared corner parent
(structure A, [G3 note](../plans/2026-12-04-vertex-junctions-design.md)).

## Options

- **A. Regular 2×2 corner fold** (recommended): prepared map proved; edits
  after treatment and fit to the neighbourhood still to prove.
- **B. Collapsed mitre**: declared singular point or segment; map not
  written yet.
- **C.** Admit only cap edges that do not end at a prepared vertical fold:
  empty for polygonal contours of the planner corpus; not useful.

## Needed from the owner

1. Choice of A (recommended) or B as the reference vertex structure.
2. Approval of coupled reconstruction of shared parents: a treatment of a
   vertical edge then edits the corner parent shared with the cap folds.
3. Target geometry for the junction rows marked "to define" in the G3 note
   (reentrant vertices).
