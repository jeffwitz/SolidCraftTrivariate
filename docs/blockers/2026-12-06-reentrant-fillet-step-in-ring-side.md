# Reentrant fillet step inside a ring patch side (2026-12-06) — resolved

Kind: capability (ring planner, vertical edge treatments).

## Observation

Single treatment sweep on ring bodies: 682/684. The two refusals are fillets
(radius 0.5) of reentrant outline corners of gen23 (`gen23-outline-0|1`,
`gen23-outline-3|4`), each next to a hole.

At the sharp corner, the reentrant cut prolongs the incoming edge and the
ring patch above it has one straight side. After the fillet, the outline
there is: straight edge, concave quarter arc, and the cut leaves the arc
end along the start tangent. The ring patch side now carries a step of the
radius (concave arc, then a convex right angle), and the Coons patch of that
ring quadrant is not certified (sampled Jacobian not positive).

## Tried

1. Cut options of the concave arc in both orders (rule 7, ring variants):
   the second option (from the arc start along the reversed end tangent)
   ends on the hole and is rejected (rule 1), so both variants give the
   same plan.
2. Ring corner filters (rule 6) and the three corner variants: the ring
   corners stay at the far face corners; the step stays mid-side.

## Options

A. Admit the second option when it ends on the hole and use it as one of
   the four ring cuts of that hole (a reentrant cut that is also a ring
   cut). Needs the ring step to recognise an existing contour-to-hole cut.
B. Make the convex kink at the arc end a designated ring corner (it has a
   right angle), so that the step lies at a patch corner instead of mid
   side.
C. Accept the refusal for fillets whose radius step falls inside a ring
   side, with an explicit message.

## Needed from the owner

Choice between A and B (both general), or C as a documented limit.

## Resolution (2026-12-06)

Owner review chose A, then B. A (a cut reaching the hole kept as one of its
ring cuts) was implemented; the sweep never used it. The real obstruction
was a separation line passing exactly through an existing cut junction,
refused by `cast`. Ending a cut exactly on an existing cut node fixed both
cases (rule 8 of the plan note); the unused bridge code was removed.
Sweep: 684/684.
