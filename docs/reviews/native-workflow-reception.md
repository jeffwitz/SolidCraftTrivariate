# From three sketches to two independent elastic fields

This is a desktop integration check on one part. The scope is the four
construction commands in the design ribbon. Results below identify the
runs and potential regressions. They do not establish an accuracy ranking
or the value of the continuum peak.

## Construct and replay

Start with an empty SolidCraft 0.63.0 document and the design ribbon of
plugin 0.6.20. Lengths are in mm. Each row uses the native result above it.

| Operation | Measured volume in mm³ |
| --- | ---: |
| Extrude the XY rectangle from (0,0) to (36,24) by 16 | 13824.000000 |
| On the top, cut a circle at (17,12) of radius 5 to depth 8 | 13195.681469 |
| Fillet the entrance with radius 1 | 13188.638368 |
| On x = 0, cut y = 9…15 and z = 6…11 to depth 17 | 12762.900951 |
| Chamfer the top longitudinal edge at y = 0 by 1 | 12744.900951 |
| Fillet the opposite longitudinal edge with radius 1 | 12737.175285 |

Check the opening by revolving the removed cross-section. Its extra
volume is π(11 + 2/3 − 3π). The transverse cut removes 510 less the
overlap 3(12 + 25 asin(3/5)) with the existing void. The two outside
treatments remove 18 and 36(1 − π/4). All six closed results are within
the 0.01% volume check. The final body has 38 native parents and 30
visible faces. Its host projection alone supplied the FEM boundary.

The first run used `67cc4377`. A second blank document with the updated
plugin reproduced the six volumes. The two histories have distinct
identities. The coordinates and all eight point and cell result arrays
were identical after the second solve. Compare arrays, since the VTU
containers have distinct metadata.

| Saved document | SHA-256 |
| --- | --- |
| First build | `8ccc4db1b256c81b138ab70155a346f62752c5fc384ba6d6496202cc558677f1` |
| Second build | `6eb178dd21be752785b83e299d6acd0df6c9cc7bdb6779a0ef33d0bc2844f7b9` |
| Additional chamfer | `2c824725a92b0002b32bc72f2eb11ad3e998cddb78bf5da26a302801b7dec6a2` |

A 0.6 mm end chamfer adjoining the 1 mm round was explicitly refused,
leaving the timeline and measured body unchanged. Retrying at 1 mm
succeeded. Opening the old solution on that revision was refused. The
new top lost 22 mm² and the recomputed axial reaction changed from
678.902664 to 656.902664 N, with 10,884 free components in both solves.

## Compare the same physical problem

Set E = 70,000 MPa and ν = 0.33. Fix the complete bottom and apply
(0,0,−1) MPa on the horizontal top only. Its area is 36 × 22 − 36π mm².
Use the Rust desktop default at q12. Open the fields in FieldCraft.
For the optional THB run, use the same two files from the study receipt.

```sh
python3 scripts/solve_native.py --model feature.json --job job.json --engine rust \
  --adaptive-thb --max-dofs 40000 --thb-levels 2 --output refined
```

The refinement stopped at its DOF budget after one local subdivision.
Rust certified the domain and SciPy solved the physical spline system.
Both runs report 249 C¹ faces, including 180 interparent faces.

For the other calculation, export the checked sidecar using
`audit-native-feature`. Import the unchanged STEP into Gmsh 4.15.2 for
meshing only. Refine near the lip, outside edges and slot. Optimize curved
elements when needed and require positive minimum Jacobians. Use MSH 4.1
physical groups for the volume, base and top. In FieldCraft 0.10.1 import
the orphan T10 mesh in mm-t-s-N-MPa, assign the solid section and activate
both the restraint and traction in the static step. Solve, save the
project with results and export VTU. Integrate half the external work
on each quadratic top triangle with a 4 × 4 mapped Gauss rule. Check
the area independently against the applied load and support reaction.

| Run | Free displacement components | Energy in N mm | Elapsed s |
| --- | ---: | ---: | ---: |
| Physical Q2 C¹ | 10,884 | 0.072150069 | 26.11 |
| Adaptive THB | 35,571 | 0.072809576 | 172.17 |
| FEM T10, h = 3.2 | 26,313 | 0.072666527 | 4.89 + 1.55 |
| FEM T10, h = 2.67 | 35,886 | 0.072785361 | 2.06 + 2.28 |
| FEM T10, h = 2.4 | 42,546 | 0.072852206 | 2.13 + 2.67 |
| FEM T10, h = 1.8 | 73,947 | 0.072989725 | 2.36 + 6.00 |
| FEM T10, h = 1.38 | 135,600 | 0.073082808 | 2.76 + 21.11 |

Times are the desktop study receipt, the complete adaptive driver, or
meshing plus FieldCraft CLI including export respectively. They include
different work and the runs overlapped. All force checks passed. The
last energy changes were below 1% on both paths and their difference
was below the 2% engineering target.

The section y = 12.15 mm uses 0.1 mm raster cell centres in x and z.
Evaluate the two spline fields directly. Invert the curved T10 maps by
Newton iteration in candidate Bernstein hulls, then differentiate the
quadratic displacements in physical coordinates. For the common set of
42,557 of 42,558 material samples, the relative Euclidean differences of
von Mises against the finest FEM were 9.63% initially, 2.85% with THB
and 4.11% for the 35,886-component FEM. The previous 73,947-component
FEM itself differed by 2.58%. These are sectional diagnostics.
The displayed FEM maximum rose from 3.54 to 4.32 MPa near the sharp
slot mouth. A mesh-independent maximum remains unresolved.

## Other construction paths

- The [boss](../capabilities/rectangular-face-profile-pocket.md) on a
  fresh 36 × 24 × 16 section added 20 × 12 × 5 mm³ after reopening.
  Previously, the old stock reader returned a missing field error.
- [Revolution](../capabilities/section-revolution.md) covered a full
  solid shaft with a shoulder and a 137° hollow sector. The saved
  snapshot auditor now reproduces their exact presentation.
- Symmetric, negative and two-sided offset extrusions produced the
  requested bounds. A periodic seven-point spline worked through the
  stock. A four-point blind pocket worked. The [seven-point blind
  floor](../blockers/2026-12-15-spline-floor.md) remains refused.

These extra bodies exercise construction and persistence separately.
Only the crossed part went through both solvers. Verify referenced
documents with `scripts/check_native_feature_document.py` and the matching
companion folder. Use `scripts/check_native_solidcraft_document.py` for
embedded operands. Both take the release binary via `--kernel`.
