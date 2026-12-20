# J2b freeze — planar blind bottoms with the original opening as an interface

Claim. First independent subgate of [J2](../capabilities/recipe-hex.md),
after the J1 annulus (readback `f65fd711`). No measurements in this
commit. S3 still has two other obligations (opening treatment and stock
round); do not advance to J3 on this result alone. No production policy.

## Fixed domains

Use the unchanged J1 sketch source `plate` for C3, square `[−12,12]²`,
height 8, centred circular opening with semi-axes 4,4. The only removal
is **from z=4 to the top**, not through. As a second, known challenge,
use the original C5 through spline in the same stock as J1, but change
its removal to `[25,50]`. This is a new blind variant, NOT a reconstruction
of C5 or its side operation. Both are known, not reserved. Include both
regardless of outcome. Do not retry with other depths on failure.

Reserve 12 new challenges i=1..12 after both knowns. Same C3 stock;
semi-axes `(3+i%3, 4+i%2)`, translation `(i%3−1, (i//3)%3−1)`,
floor height `2*(1+i%3)`. Four rational quarters as in J1. No changes to
code or gates after inspecting the reserve. Separate capability suite:
≥50 seeded circular pockets and transformed copies, near misses including
an invalid floor, extra operation and exhausted size budget. Replay all
claim cases after a proper quarter turn, translation and positive scaling.

## Construction and hard gates

Use the J1 two radial layers, break 1/4, four axial layers and a floor
on an interior layer boundary. Same clocks, fan, sector search and exact
closed-cell quality gates as J1, but enforce **even** angular count ≥6
before assigning the cap. Limit to 256 total hexes including the fill.
Below the floor keep the first two layers, add a ruled collar **inside**
the wall extension and a non-collapsed core. For one of two cyclic pairings
join alternate nodes of an inset polygon to its centre by bilinear quads.
Search inset factors `1/2, 1/3, 2/3` in order. Normalize shared homogeneous
weights exactly; sector search, pairing and scale are not owner defaults.
No change to an opening or a design station to obtain an even count.

Require complete conformity (all three coordinates and weight, oriented),
positive weights, degrees ≥2, positive det and κ₂ ≤50 on every closed cube
in original cell coordinates, complete exact coverage once in each slab,
nonempty planar bottom with provenance, no omitted blind pocket,
byte-repeatability and reproducible station order. Refuse any uncertainty.
Report any extraordinary interior edges including their location. No field.

Independent readback, committed before claims: derive adjacencies from
coincident 3D homogeneous nets up to face symmetries, check boundary counts
and orientation, the blind interval, closed wall and bottom perimeter, and
that the stock and removal walls agree with the source by J1 polynomial
identity tests. Check the bottom area and total volume by order 12 tensor
Gauss against πab or the exact Green integral, and stock area times height
minus opening area times **cut depth**, both to 1e−9 relative. Veto invalid
bounds on a 5³ grid including endpoints as in J1. These numerical checks
are not the proof. Report known cases and the reserve separately and retain
all failures, including incomplete outputs. Each gate is required for a pass.
