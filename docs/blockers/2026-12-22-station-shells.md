# Product decision: a closed path can seal an opening

**Blocked:** L5's 100% single-shell STEP criterion, not the creation of the
body. Keep the [22 December result](../results/general-sweeps.md) failed.

The development example and then the frozen `revolution/2` and
`revolution/16` results reproduce the same topology. The complete turn is
away from the axis, so the swept section is a product with a circle. With
no end caps, the outer contour and the inner contour generate **disjoint**
boundary components of a single connected solid. In an open extrusion the
caps connect those walls. Genus is not a shell count.

The independent reader requires exactly one root and a valid solid before
it counts shells. It returned 5 on both retained files (second shell), before
its moment check. Read-only inspection found a `BREP_WITH_VOIDS` with two
`CLOSED_SHELL` entities in each. A separate OCCT integration of each shell
and the whole solid agrees with the expected outer volume minus the sealed
void and with the centre on the revolution axis. A separate set of 18
inside/outside probes also found the cavities empty and the walls at the
expected radial positions. [Measurements and hashes](../results/general-sweeps/README.md#two-retained-step-files).

Neither omitting the inner wall nor connecting it to the exterior is a valid
fix: the first fills the void, the second cuts the design. Replacing the
reader or changing the denominator after the draw is not allowed.

**Owner decision for future draws:**

1. Recommended: require one valid connected solid, and independently predict
   the number of boundary components from the recipe. For these products of a
   connected section with *h* simple disjoint through holes: one shell for an
   open, capped motion; **1 + h** for a closed, seam-identified motion. Verify
   orientation, containment, void occupancy, volume and centroid. Do not apply
   this formula to unrelated Boolean results.
2. If a consumer cannot accept cavities, explicitly exclude sealed-void designs
   from that consumer's profile before drawing. Keep the native geometry intact.

Either option needs a new, prospective protocol and fresh draws with the
missing exterior controls. No decision changes the present table or grants
mechanical admission. No reserve work or merge is implied.
