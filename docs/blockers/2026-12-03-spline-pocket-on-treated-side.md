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
supplies an exported current operand instead. Before the section changes, at the two diagnostic depths,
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


## Shallow cut on the captured spline

The native rectangular-stock comparison at 1 mm now builds a blind pocket
with the three cubic spans and the closing line. Independent FreeCAD STEP
readback returned one closed, valid solid of volume 19056.056657015 mm³.
The 40 × 12 × 40 mm prism therefore loses 143.943342985 mm³. Its independently
read pocket tool has the same volume to the reported precision.

The shallow tool fits inside material, but inserting this rectangular result
into the finished body requires matching the original sector interfaces.
In the stored controls the seam crosses x = 40 at y = 16.047678252 mm and
x = 39 at y = 16.542711767 mm. Extruding the entrance seam misses the
backing seam by about 0.495 mm. On the floor plane at z = 10 the two sector
traces have parametric midpoints displaced from their endpoint averages by
+0.1102 mm and −0.1661 mm respectively. Refining a knot vector preserves
these values. A linear rectangular chart therefore cannot be identified
with these charts by an affine change of parameter. The outstanding work is
a shared floor chart with matching restrictions into the surrounding
material. A complete transaction must still audit that body and replay it.

## Constructed shallow stock restriction

`cargo test --release --test ruled_side_stock` reconstructs the twelve-parent
stock and intersects the two support spans with the physical plane x = 39.
For homogeneous opposite faces A and B of a span ruled in v, put
a = L(A), b = L(B), D = a − b, where L is the plane equation with a > 0
and b < 0 throughout. The two exact restricted nets have endpoint sheets
(DA, aB − bA) and (aB − bA, DB). The shared sheet lies on L = 0. For every
fixed pair of tangential parameters, these are the two affine restrictions
of the original ruling at v = a/D. This preserves orientation and coverage
in each audited source span.

Their union contains the entire box x ∈ [39,40], y ∈ [2,39],
z ∈ [2,9.5] mm. Four dyadic subdivisions give positive-weight coefficient
bounds enclosing every quantized sketch span strictly inside its YZ outline.
Two temporary degree-(1,1,1) charts reproduce that physical box exactly
in i64, with a bit-identical common face. The seam's ordinate changes from
4011919563/250000000 on the side to 198512541209/12000000000 at the floor.

The exact nets preserving the original tangential parameterization exceed
i64 after exact degree reduction. The rectified charts use a different
parameterization. To apply a pocket, the material around the box must
still expose compatible traces, including across its two height planes,
and mate to the pocket outside, floor and side maps. Adding the box back
inside the unchanged stock would overlap existing material. The deeper
case still requires intersection with the old opening.
