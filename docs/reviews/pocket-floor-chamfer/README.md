# Blind pocket floor chamfer in the SolidCraft desktop

## Original failure

An isolated SolidCraft 0.52.0 desktop reopened a copy of the saved 8 × 8 × 5.25 mm
native demonstration part. It contains a centred circular blind pocket of
radius 1 mm and depth 1.5 mm. The existing opening fillet has radius 0.0625 mm.
The production plugin was 0.6.1 on source revision `81fcf133`.

The live host reported four circular floor arcs at z = 3.75 mm. Each belongs to the
floor face and one cylindrical-wall region. Using the desktop control connection,
select one arc and run the native chamfer command at its dialog default,
0.25 mm. Repeat with all four floor arcs. Both selections returned
`section_pick_not_a_cap_edge`. The two complete host measurement records before
and after these refusals were identical, including volume 331.28227036647536 mm³.
Neither lowering the size nor expanding the selection addresses the missing
floor-edge operation on that revision.

For an equal-leg 45° chamfer on this concave junction, the admissible witness
leaves a flat floor of radius 0.75 mm and a straight wall between the upper
chamfer edge and the start of the existing opening fillet. The expected
material added by the chamfer is π(R d² − d³/3) mm³, obtained by integrating
the circular shell wedge through its height, with R = 1 mm and d = 0.25 mm.

[Original 0.6.1 desktop error](baseline-refusal.png). After selecting an arc
through the connected host, actual button clicks opened **Chanfrein** and
submitted the displayed default. The red dialog diagnostic matches both API trials.
