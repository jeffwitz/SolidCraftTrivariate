# Claim · Directional grading of a loaded step

**The plate misses the displacement target.** Keep the offline option
experimental. The [protocol](protocol.md) was frozen at e72fc9ca8 before
the directional comparisons. Rust implementation at 3e92ebd2c. One
4 mm transfer on the known plate, no parameter selection on that body.
No change to the design, default field, saved study or installed commands.

## Controls

Both concentric designs were created and reopened in SolidCraft. The
native assembly had eight parents in each case. Independent STEP checks
found one valid solid on each side and zero measured cut volume in both
directions. See [geometry checks](geometry.txt). The axisymmetric FEM
uses a separate Q2 displacement basis on three rectangular meridian
regions with five-point Gauss quadrature in both directions. The reference
includes hoop strain and radial integration weight. At each of 64
stations the radial displacement is rotated into the actual Cartesian
frame. Half work and the full vector norm are compared to the 32 mesh.

| Control | Mode | Scalar entries before clamp | Energy error % | Displacement error % |
|---|---|---:|---:|---:|
| First | FEM 16 to 32 | | 0.020505 | 0.034668 |
| First | Footprint | 17,856 | 1.444697 | 1.822101 |
| First | Planar | 23,808 | 0.901459 | 1.160879 |
| First | Height | 24,432 | 1.250531 | 1.543515 |
| First | Both | 32,592 | 0.197273 | 0.437192 |
| Transfer | FEM 16 to 32 | | 0.018330 | 0.031055 |
| Transfer | Footprint | 38,784 | 0.611608 | 0.721244 |
| Transfer | Both | 61,344 | 0.082817 | 0.084377 |

For the first control neither single direction meets both 0.5% gates.
The joint candidate does on each control. Compressive forces match
the analytical annuli at 1 MPa, with relative imbalance below 3e-14.
[Measurements](measures.txt) list the case and mode, scalar count,
signed force in N, relative imbalance, half work in N mm and both
percent errors. Reference rows omit count, force and imbalance.

## Plate

Exact same native file as the [previous comparison](../column-face-loads/README.md)
and original installed plate. Clamp feature-1 and pressurize only feature-3.
The locally refined tetrahedral pair changed by 0.107428% in energy and
0.175247% in displacement. The joint solution has 138,459 scalar entries,
a force of -54.781521897 N and relative imbalance 3.649e-14. Half work is
0.000355705664388 N mm versus 0.000354179107276 N mm. Energy passes
at **0.431013%**. Displacement fails at **0.515462%**. The earlier
3 mm footprint result remains a failure on both measures. The two
grids have different bulk sizes. This comparison cannot isolate a single
cause or bound continuum error.

A [post-failure breakdown](diagnostic.md) was fixed at 2e4ffcecd
before partitioning the previously saved fields. All 320 probes enter
the norm. Of the squared difference, 98.5659% comes from the 44 probes
between 1 and 5 mm of the loaded shoulder and 1.4341% from the 276
beyond 5 mm. No displacement station lies within 1 mm. The axial
component contributes 79.0135% overall. The two references also differ
predominantly in the middle band. See [all bins and maxima](distribution.txt).
The fractions use the global squared discrepancy of each field pair.
The [traction study](../column-traction/README.md) includes actual edge
probes on earlier meshes. No stress claim here.

## Reproduction

Use an empty output directory, the release column-elasticity binary,
wide_columns, SolidCraft CLI and FreeCAD Python. Use Python with NumPy,
SciPy, Gmsh and CVXOPT, with assertions enabled. ROOT contains the
[local FEM pair](../column-face-loads/README.md) and r3 contains the
original body and its .local.3.npz measurements. From this directory:

```sh
mkdir "$OUT/controls"
python3 controls.py "$OUT/controls" "$SCT_WIDE_COLUMNS" "$SCT_FREECAD_PYTHON"
python3 axis.py "$OUT/controls"
python3 evaluate.py "$SOLVER" "$OUT/controls" &&
    python3 plate.py "$SOLVER" "$ROOT" "$OUT/plate"
```

The plate command records the field and exits nonzero on the missed
gate. Run the separate diagnostic on saved files without a new solve:

```sh
python3 breakdown.py "$ROOT" "$OUT/plate/both.npz"
```

FieldCraft reopened the embedded experimental result with the external
VTU moved aside (100,968 display points and 75,456 display cells, u in
mm). These counts describe the visualization only. No private histories,
requalification of existing designs or change in deployment.
