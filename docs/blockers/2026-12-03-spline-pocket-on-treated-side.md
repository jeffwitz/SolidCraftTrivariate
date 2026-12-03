# Blind side pocket across a treated through-opening

The saved sketch closes three cubic spans of one fit spline with a line on the
side plane x = 40 mm of the finished stock. Its linked projections belong to
the support. The sketch lies on two persistent side regions, sectors 3 and 4
of the lower layer. Their common seam meets the side at y ≈ 16.048 mm through
the height of the sketch. Both of the first two spans cross the seam (their
successive endpoint ordinates are 3.2, 38.6 and 15.8 mm). The input has twelve
parents and four earlier treatments: both opening lips and two adjacent
bottom stock edges.

## Reproduce from the tracked stock

```sh
cargo run --release --locked --offline --example lateral_spline_cut_probe
```

The example rebuilds the four edits. An optional final argument after `--`
supplies an exported current operand instead. At the two diagnostic depths,
1 and 12 mm, running it with the captured operand gave:

| Path | Result |
| --- | --- |
| Native treated-stock cut | `through_cut_requires_treated_native_stock` |
| Build rectangular comparison stock and cut | `profile_control_hull_must_be_strictly_inside_stock_face` |
| Enlarge the comparison rectangle | `face_profile_jacobian_unresolved` |
| Build the standalone tool with enclosing bounds | 12 native blocks |

The legacy through-cut builder replays a different operand history and
requires nested rectangular layers along the tool axis. Replacing the stock
by a rectangular envelope loses both the opening and earlier edits. The
first cubic has a control outside that rectangle even though its physical
curve fits. The existing curved-section planner also rejects curved loops
with material on both sides at a blind floor. Changing a single admission
check does not provide any of the missing interface or coverage proofs.

## Geometry and native construction required

An independent OCCT check on the saved current STEP and authored profile
gave a planar area of 143.943342989 mm². At 1 mm depth, the removed volume
is 143.943342989 mm³. At a diagnostic depth of 12 mm the old opening clips
the pocket: 1660.980826992 mm³ of material removed versus a complete tool
volume of 1727.320115865 mm³. These are comparison measurements; the depth
entered in the original interaction was not recorded.

For a shallow pocket, partition the affected side charts along the new
profile and existing sector seam, provide native walls and a coupled blind
floor, then certify coverage of the remaining material. Preserve the
unaffected parents and all external interface maps, and persist the
operation against the current operand for replay. A closed spline across
two existing tensor faces cannot be introduced solely by inserting knots
along their parameter axes.

For a deeper cut that intersects the old opening, also construct and
certify the intersection curves and update both sets of boundary regions.
This includes the rounded lips wherever the swept profile reaches them.
Subtracting the full volume of an independently certified tool double-counts
void. Both depths require an operator on the current solid; neither example
qualifies such an operator.
