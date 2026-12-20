# Do voxel medial junctions and terminations locate existing hex defects?

**STOP.** [Protocol `e0dd02a2`](voxel-medial-screen-protocol.md) · [implementation
`851a9233` and replay](../../scripts/experiments/voxel_medial_screen/README.md) ·
[hex inventory `ca92592f`](curved-hex-inventory.md) · [handoff](../blockers/2026-12-19-voxel-medial-screen.md).
No new mesh, mechanical solve, native edit or tolerance. A hit means that at
least one object sample lies within 2 mm of a **candidate junction or end**,
not that the object's bad point lies there. The matched rate is the mean
across ten nearest size/depth controls per target, with reuse.

![Mid-range sections and matched rates](voxel-medial-screen/screen.png)

## Primary result

Grid A and B have 0.2 mm pitch and differ by half a voxel on each axis.
Full = two removals, outer R2 and complete opening bevel. Prior = reserved
related revision before the last edit; code committed before that replay.
Not an independent CAD family. `Raw` pools all comparison objects: full
1,205 matching pairs or 735 keep/split cells; prior 693 pairs or 449 cells.

|Body / grid|Target|Hits|Rate %|Raw %|Matched %|Δ points|
|---|---|---:|---:|---:|---:|---:|
|Full A|Conflicts|193/253|76.28|65.81|74.51|+1.78|
|Full B|Conflicts|194/253|76.68|62.74|76.13|+0.55|
|Prior A|Conflicts|95/128|74.22|64.36|74.77|−0.55|
|Prior B|Conflicts|97/128|75.78|64.36|74.22|+1.56|
|Full A|Nonregular|99/100|99.00|95.37|75.00|+24.00|
|Full B|Nonregular|55/100|55.00|89.25|31.10|+23.90|
|Prior A|Nonregular|95/96|98.96|94.65|100.00|−1.04|
|Prior B|Nonregular|85/96|88.54|93.99|100.00|−11.46|
|Full A|Angle|34/36|94.44|95.37|90.00|+4.44|
|Full B|Angle|34/36|94.44|89.25|90.56|+3.89|
|Prior A|Angle|26/26|100.00|94.65|92.69|+7.31|
|Prior B|Angle|26/26|100.00|93.99|93.85|+6.15|

**Decision.** Required on both phases and revisions: ≥50% hit, ≥15 pp above
matched control and ≥1.5× its rate, for conflicts **and** the same additional
cell class. Conflicts fail everywhere. Only Full B nonregular passes all three
inequalities in isolation. Full A nonregular misses the ratio (1.32×); on
both prior grids every matched nonregular control is also hit. The criterion
is intentionally demanding and a 1.5× ratio is mathematically unattainable
when controls exceed 2/3. Even ignoring that ceiling, conflict differences
are small. No post-hoc relaxation. Using 1 or 3 mm rather than 2 changes
full A conflict coverage to 58.10% or 93.28%; coarse 0.4 mm at 2 mm gives
79.05% vs 78.85% matched. No inference of independent observations or causal
mechanism. The narrow claim concerns **old first-choice split disagreements**,
not whether layers could improve a new topology.

## Method and checks

Use the checked native companions and the external face windows of the
inventory. Sample rational parent faces including the interiors of both
caps, not just outlines. The per-axis step comes from sampled speeds, not a
certified sampling bound. Round to lattice sites and choose one nearest sample
per occupied voxel (last tied region wins). Retain source region and coalesce
by feature plus complete design lineage (20 labels on full, 17 on prior).
6-connected exterior flood fill assumes openings communicate with the outside;
**not** an exact atlas membership or valid for arbitrary enclosed voids.
SciPy EDT returns a nearest occupied grid site, not a continuous CAD foot.
One winner cannot represent every tie. A switch between different labels
with competing ray lengths and angles gives a sheet sample. Adjacent walls
can generate genuine wedge bisectors. Two feet on one lineage are missed.

Use a third competing label from nearby sheet edges for a junction. End
candidates have a one-sided distribution of nearby sheet points projected
into the local bisector tangent plane. These masks can include sampling
artifacts and need not form a manifold. No distance computed from stresses,
hex acceptance tags or target locations. After extraction score the same
27 cell / 9 face samples on every grid, with matched controls selected anew
per grid using the protocol. Depth itself is discretized, so both target and
matched rates can change with phase.

|Body / pitch|Occupied sites|Regions represented|Sheet points|Junctions|Ends|Union|Volume discrepancy %|
|---|---:|---:|---:|---:|---:|---:|---:|
|Full 0.4|168418|548/626|165078|15744|13027|21956|0.1202|
|Full A|675861|587/626|674633|32489|27297|46279|0.1112|
|Full B|677111|572/626|673264|32268|26870|45636|0.1367|
|Prior 0.4|168446|470/535|164956|15744|13028|21958|0.1224|
|Prior A|676144|500/535|674722|32427|27301|46226|0.1128|
|Prior B|677180|488/535|673692|32003|26855|45353|0.1366|

Counts are voxel samples, **not** counts of distinct topological curves.
All six volume diagnostics pass 2% against [native integration](opening-bevel-fit/material.json).
All 128 random interior checks per grid agree with an independent KD-tree
on the **same sites** (maximum distance difference zero). Five manufactured
unit tests passed. `review.py` recounts the rates from individual distances.

**Exploratory resolution check, not a gate.** On the full part the number
of sheet rays whose winning region has the native chamfer role is 0, 88,
449 across coarse, fine A, fine B (0, 55, 268 on the union). The 0.25 mm
bevel is poorly resolved. Even the coarse voxel estimate reverses the sign
of the small volume change. Do not equate global volume agreement with
preserving a small edit; these data do not isolate the cause of the phase
sensitivity. An accurate labelled CAD distance could behave differently.

[Full metrics](voxel-medial-screen/feature-medial.json) · [Prior metrics](voxel-medial-screen/before-medial.json) ·
[all individual distances and control indices](voxel-medial-screen/).
Return to coordinated H0. No result here on M3, concentric FFF, harmonic
maps, stiffness, stress or the quality of an alternative hexahedral layout.
