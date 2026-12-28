# Strong C⁰ coupling against SolidCraft STEP FEM

**Decision for the pilot, 24 December 2026.** Continue as an experimental
route. Keep the current default. Strong assembly succeeded where the
temporary tensor partition cannot terminate. Only one of eleven loads met
every frozen numerical gate. Agreement at one level is insufficient.

[Protocol](../strong-coupling-fem-protocol.md) at 7d2851797 before measurement.
[Moved opening](../strong-coupling-fem-supplement.md) and [width control](../strong-coupling-fem-width.md)
were added separately. The offline solver was committed at 6aa975746 before
the two reserved cases. These are internal variants, not independent samples
of new designs. Results include all cases.

## What required the change

M is the actual [contracting cycle](../../blockers/2026-12-23-contracting-section-view.md).
Transporting a positive coordinate around the four interfaces gives
7t/16, hence infinitely many distinct cuts. M3 scales the width by 1/2
without changing any parameter interval. They are two geometries on one
obstructed layout. This rules out finite propagated tensor closure on that
layout only. It does not rule out a different matching decomposition.

| ID | SolidCraft design | Native parents | Native spans | Temporary matching cells |
|---|---|---:|---:|---:|
| M | Four openings, 200 × 140 × 17 | 16 | 35 | impossible on this layout |
| M3 | Same topology, 200 × 70 × 17 | 16 | 35 | impossible on this layout |
| M2 | M with shifted skew hole, height 24 | 21 | 41 | 98 |
| B, B2 | Plate with centred or offset cylindrical boss | 24 | 26 | 86 |
| S, S2 | Two stepped shafts | 20 | 32 | 64 |

The original stock-interval language could not add material above the
base for B and S. The new research assembly treats an outer prism and a
continuous core rising through the shoulder. It pairs the restricted side
faces using the original circular arc intervals. Both B and S admit finite
matching views after construction. Their role here is to control the cost
and accuracy of propagation. Counts are geometric cells before field
refinement, not counts of free coefficients.

## What was measured

SolidCraft CLI 0.63.0 rebuilt seven editable documents. The offline native
builder and SolidCraft command generator use the same dimensions. No STEP
or FEM coordinates enter native construction. This is not a general import
of arbitrary saved histories. Rust P1 supplied planar cells for the raised
solids and the existing bridge planner supplied the perforated sections.
The comparison retains physical heights. Each assembled body passed native
structure and orientation checks. All original spans were classified regular.
The seven STEP pairs each contained one valid solid per side. Both OCCT
differences measured zero volume. See [material](material.json) and
[span classes](controls.txt). This is a numerical exchange check.

The offline IGA solver uses a rational biquadratic section field times a
quadratic axial field, with C⁰ joins. It is an independent script on the
native span data, outside the shipping solver. A nodal change of basis
represents each rational Bernstein field. Every common trace interval
contributes exact equations for the displacement. After cross multiplication
the numerator has degree at most four, so five distinct rational evaluations
per interval determine it. Rational elimination checks all equations,
preserves constants and verifies physical affine reproduction. [Incidence](incidence.txt)
cross-checks the side candidates against the saved native interface graph.
The upper column reuses the physical displacement below at the shoulder.
The worst planar expansion used three free coefficients per row in these
runs. There was no propagation across the tensor grid, mortar, Nitsche,
penalty or multiplier. The elimination is global. No theorem bounds its
support on other geometries. Intersecting non-nested trace spaces may reduce
approximation order even if the equations are consistent.

Netgen independently reads the SolidCraft STEP and NGSolve uses quadratic
tetrahedra with order-two geometry. Both solve static linear elasticity
in mm, N and MPa. The bottom of each raised part is fixed. X and Z denote
separate uniform +X or −Z tractions of 1 MPa on the top disk. Plates with
openings have a fixed left end and a −Z end traction on the right. The
curved FEM mesh approximates each loaded disk. The largest area discrepancy
at the comparison level was 0.021% or less. Neither force was rescaled.

## Frozen comparison

Work is the load functional on the solution, twice strain energy, in N mm.
Gap is absolute relative to FEM. Changes are absolute relative to the newer
level, n=2 to 4 for IGA and the last two prescribed mesh sizes for FEM.
The extra column gives the gap for a separate diagnostic level, n=5 versus
h=1.75, 1.6 or 6 mm for boss, shaft or perforated plate respectively.

| Load | IGA work | FEM work | Gap % | IGA change % | FEM change % | Gate | Extra gap % |
|---|---:|---:|---:|---:|---:|---|---:|
| M Z | 1331.6247 | 1343.9269 | 0.915 | 1.227 | 0.477 | FAILED IGA | 0.905 |
| M3 Z | 666.16576 | 669.2873 | 0.466 | 1.110 | 0.548 | FAILED IGA | 0.621 |
| B X | 0.080200756 | 0.080466178 | 0.330 | 4.153 | 3.896 | FAILED IGA,FEM | 0.553 |
| B Z | 0.014897955 | 0.014923055 | 0.168 | 1.753 | 1.274 | FAILED IGA,FEM | 0.219 |
| B2 X | 0.11197877 | 0.11310129 | 0.992 | 5.423 | 3.486 | FAILED IGA,FEM | 1.239 |
| B2 Z | 0.010102722 | 0.01013688 | 0.337 | 1.992 | 0.960 | FAILED IGA | 0.402 |
| S X | 0.53847717 | 0.5419054 | 0.633 | 2.660 | 0.970 | FAILED IGA | 0.675 |
| S Z | 0.017469171 | 0.017499936 | 0.176 | 1.041 | 0.391 | FAILED IGA | 0.217 |
| S2 X | 0.49030817 | 0.49187994 | 0.320 | 2.060 | 1.331 | FAILED IGA,FEM | 0.437 |
| S2 Z | 0.028986725 | 0.029007806 | 0.073 | 0.777 | 0.530 | PASS | 0.149 |
| M2 Z | 962.66106 | 962.75844 | 0.010 | 1.159 | 0.426 | FAILED IGA | 0.099 |

All eleven gaps are below 2%. For the original nine loads only S2 Z passes
both 1% change tests. Neither supplemental load passes both. All failed
gates stay failed. At the extra level the worst gap rises to 1.239% (B2 X).
An n=4 to 5 change is a smaller refinement step than doubling the resolution.
It cannot establish convergence. The worst frozen relative force and moment
imbalances are below 5e-10. Increasing the middle IGA quadrature from 8 to
12 points per planar direction changes work by less than 4e-7 percent.
The maximum relative volume discrepancy of host, exported STEP and IGA
against analytic material is below 2e-11. The tetrahedral mesh volume is
recorded separately. [Gate data](summary.csv) and [all measurements](measurements.jsonl).

## Matched comparison and next decision

The same solver on propagated control nets at n=4 gives the following
absolute work differences, relative to the matching result. Each matched
control had zero partial joins in the derived section.

| Cases | Direct free DOFs | Matching free DOFs | X gap | Z gap |
|---|---:|---:|---:|---:|
| B | 62,256 | 132,528 | 1.032% | 0.444% |
| B2 | 62,256 | 132,528 | 1.454% | 0.524% |
| S | 72,240 | 98,352 | 0.00031% | 0.00003% |
| S2 | 72,240 | 98,352 | 0.00031% | 0.00004% |
| M2 | 73,926 | 174,636 | — | 0.191% |

Matching adds local resolution, so these differences cannot be attributed
solely to the coupling. Target B2 under lateral load next. Compare at equal
unknown counts and concentrate refinement on the two sides of the shoulder.
Check local displacement and stress away from the sharp edge against
independently refined FEM before promoting this construction. No statement
on peak stresses, arbitrary topology, accuracy in production or runtime.

## Reproduction

Use an empty output path, a shell with the repository's Rust dependencies
available offline, SolidCraft CLI and a Python environment with NumPy 2.4.4,
SciPy 1.17.1, CVXOPT 1.3.3, NGSolve and netgen-mesher 6.2.2608. The second
argument is the separate Python interpreter importing FreeCAD 26.3.0 and
Part (OCCT 7.8.1). The individual stages were executed locally. The wrapper
collects them in order. Mesher numbering and rounded results may vary.

```sh
bash scripts/experiments/strong_fem/replay.sh /tmp/sct-strong-replay /home/jeff/Code/FreeCAD/.pixi/envs/default/bin/python
```
