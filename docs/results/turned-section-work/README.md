# Sensitivity to placement of one perforated section

Changing the drawing's in-plane angle changed the volume layout and
the strain energy on a coarse grid. The difference in energy decreased
at the finest common spacing, including on the held-out drawing.
The cost and remaining sensitivity to refinement merit separate checks.

This is a finite comparison under the [frozen protocol](protocol.md).
The first two placements at 30 mm were known before freezing it. The
31.25 degree drawing was held out. The [archive](inputs.zip) includes
each editable SolidCraft source, its STEP, the surface identities and
the load case. The [observations](record.json) and [table](measurements.csv)
include all 33 settings, comprising 27 successful solves, three IGA
refusals and three tetrahedral grids skipped after meshing.

## What changes under rotation

Fix the complete base and press on the top of the raised ring at 1 MPa.
Both independent area measurements and the FieldCraft resultants agree
with an axial load of −1865.32064 N. The saved design volume is
241117.23616 mm³ in all three configurations. The absolute relative
volume discrepancy is below 1e-10 for each completed solve. The rotated
inputs round coordinates to six places. Equality of volumes would not
show pointwise identity of the surfaces.

| IGA spacing, mm | 0°, N mm | 17°, N mm | change | 31.25°, N mm | change |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 30 | 0.128766 | 0.127364 | **−1.089%** | 0.127351 | **−1.099%** |
| 20 | 0.128768 | 0.127936 | **−0.646%** | 0.127351 | **−1.100%** |
| 12 | 0.129117 | 0.128739 | −0.293% | 0.128665 | −0.350% |
| 8 | 0.130114 | 0.129893 | −0.170% | 0.129963 | −0.116% |

The difference is relative to the 0° energy on the same row. Bold
values exceed the 0.5% flag. The held-out change initially grows, then
decreases. At 8 mm the spread relative to 0° is below 0.2% on both
drawings. From 12 to 8 mm the energy still increases by 0.77%, 0.90%
and 1.01% respectively. Agreement between placements alone cannot
establish convergence.

| Placement | CAD parents | IGA knot cells at 8 mm | IGA unknowns at 30 mm | IGA unknowns at 8 mm |
| ---: | ---: | ---: | ---: | ---: |
| 0° | 136 | 14408 | 103038 | 320889 |
| 17° | 96 | 5328 | 18936 | 94395 |
| 31.25° | 76 | 6023 | 20589 | 101100 |

In the first two layouts the pierced base contributes 128 and 88
parents. Their geometric knot vectors have eight and two intervals
through that height, respectively. The other eight parents form the
upper ring. The [quality planner](../../../src/section_patches/regular/quality/grid.rs)
chooses divisions jointly for a column. This helps explain why the
coarsest solver request already has a large number of spans at 0°.
It is an observation about these layouts, not an attribution of all
the energy change to the vertical grid. The edge refinement request
at 30 mm exceeds the solver limit of 9.6 million stiffness blocks
in all three orientations. No reported row substitutes a uniform solve.

## Independent comparison

The same named STEP for each orientation underwent a second solve with
Code_Aster 18.2.1, Gmsh 4.15.2 and quadratic tetrahedra. The changes
below use consecutive completed levels within each family.

| Placement | Uniform 5 mm, N mm | 7 to 5 mm | Graded 12.6 mm, N mm | 18 to 12.6 mm | IGA 8 mm vs graded 12.6 mm |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0° | 0.129581 | +0.316% | 0.130561 | +0.208% | −0.342% |
| 17° | 0.129606 | +0.287% | 0.130552 | +0.190% | −0.505% |
| 31.25° | 0.129641 | +0.291% | 0.130546 | +0.197% | −0.447% |

No matched tetrahedral spread exceeded 0.5%. The graded 9 mm meshes
exceeded the 700000 unknown cap each time. The 17° comparison between
the two methods is slightly beyond half a percent. It is a different
comparison from the matched rotation test. Neither sequence supplies
a converged oracle. This test gives no stress accuracy or general
coverage result. It does not justify choosing the cheapest orientation
before a local convergence study.

## Reproduce

From the repository root, `make check-fem-reference-parts` rebuilds the
comparison in memory and checks the archived inputs and case definitions
using the Python standard library. The [benchmark guide](../../../benchmarks/fem-reference-parts/README.md)
lists the environment requirements for a new run. Use fresh scratch space
and a full clone of the FieldCraft fork at `$FC`. Both repositories must
contain the revisions below. Set `$P` to the absolute path of the Python
executable with Code_Aster and set `$W` to an absolute working directory.

```sh
cd benchmarks/fem-reference-parts
python3 build_tools.py "$FC" "$W/tools" \
    --kernel-revision 85190996351204af524b6c736fa344579b1eb5f1 \
    --host-revision e08e9e83a30c79375fbfb5518ff242d724afdc6a
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
"$P" turned.py "$W/run" "$W/tools/fieldcraft_case" "$W/tools/material"
python3 turned_table.py "$W/run/record.json" "$W/comparison.csv"
```

The full replay creates drawings from the source history, solves through
the command engine and runs each reference mesh serially. It keeps the
100 GiB free-space check. Use `--resume` only with the same inputs and
programs. A regenerated STEP header or an independent mesh may differ.
The tests of the recorded table compare the saved observations exactly.
