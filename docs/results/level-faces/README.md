# Partial faces across a change of level

**24 December 2026 · Offline experiment.** Both final nested solves
pass the [frozen protocol](protocol.md) on two whole SolidCraft parts.
The lower grid is unchanged by the footprint. A blind pocket takes
pressure on the floor alone. An offset boss takes it on the top alone.
These results support continued use of strong displacement elimination
for nested rectangular faces. There is no change to the Rust solver,
CAD plugin, persistence or default route.

[Host and native geometry](geo.log) · [All runs](fields.csv) ·
[58 checks](criteria.csv) · [Individual probe differences](sites.csv)

![Cross sections and probe positions](levels.svg)

## Whole parts and loads

The [input](../../../scripts/experiments/strong_fem/levels.json) is a
pair of box commands per part, executed by SolidCraft CLI. The offline
[builder](../../../scripts/experiments/strong_fem/level_body.py) takes
the same operations and constructs the existing native NURBS body
representation. It uses no host STEP data. It requires a stock at the
origin, positive integer millimetre dimensions and an interior rectangular
tool that ends flush at the top for a cut or starts there for an addition.
The lower plate is 48 × 32 × 8 mm. The level change is 8 mm. The
18 × 14 mm tool starts at (17,7) or (19,11) in the plane.

The native body uses a full lower prism. The pocket has four disjoint
upper frame strips, the boss one upper prism. Opposite faces share
their exact intersection rectangles. The complements are exposed.
Rust checks structure, orientation and regular spans before native
STEP export. Independent OCCT checks find one valid solid on each
side, equal bounding boxes within the verification tolerance and zero
measured missing and extra material. Counts below are geometric.

| Part | Volume (mm³) | Native regular parents | Native interfaces | Temporary conforming cells |
|---|---:|---:|---:|---:|
| Pocket | 22,560 | 5 | 8 | 17 |
| Boss | 14,304 | 2 | 1 | 10 |

Both admit a fully aligned decomposition. The purpose is to test how
much propagation can be avoided. The aligned mechanical control uses
the same native body, adding the upper analysis cuts across the base.

Clamp the whole x=0 side. Apply 1 MPa towards −Z on the tool footprint.
The FE mesher identifies one plane of the required area and centroid
on the host STEP. For the pocket the IGA integrates the lower Q2 basis
over the clipped footprint exactly by a product of three-point Simpson
rules on each subinterval. This leaves the rest of the plane unloaded.
For the boss it integrates the upper cap. Both give 252 N. Applied moments
about the origin are (−3528, 6552, 0) and (−4536, 7056, 0) N mm.
Use isotropic linear elasticity with E=210000 MPa and ν=0.3.

## Why the trace can be tied strongly

The admitted plane uses affine rectangular maps with parallel axes,
equal unit weights and continuous piecewise biquadratic displacement.
The upper grid contains all lower breaks within the contact and all
footprint edges. A frame side can be partly free and partly joined.
Separate those portions along already present upper grid lines before
checking edge coverage. This gives eight analysis rectangles on the
frame, with no change to its four native parents.

1. Check strict ordering and inclusion of the coarse breaks on both
   axes. Each upper element then lies inside a single coarse element.
   Reject a missing cut. The inclusion check relies on the aligned
   affine maps of this builder.
2. Use exact rational Lagrange restriction at each fine node. Check
   reproduction of 1, t and t² on each axis. Products reproduce all
   nine tensor monomials. Both fields are Q2 on the fine rectangle,
   so agreement of the nine coefficients in nodal form proves equality
   throughout it. On a coarse grid line either adjacent element gives
   the same trace by continuity. The check precedes conversion to
   floating point for the linear system.
3. In-plane assembly must identify precisely the duplicate physical
   nodes and give a single unit entry per row. Every upper base node
   therefore has one restriction row, even at shared edges and corners.
   A clamped slave can only use clamped masters. The assembled map keeps
   every lower unknown and every upper unknown above the interface.
   This identity submatrix proves column independence. Any lower trace
   extends to the upper grid. There are no cycles, weak terms or
   constraints among the lower modes.

Each slave uses at most nine nodes of one lower element, in one step.
Only the lower parent and the contacting upper parents participate.
The nested counts at the finest level follow. Support counts distinct
lower scalar nodes used, including boundary values before the clamp.

| Part | Upper interface nodes | Interpolated | Lower support | Width | Depth |
|---|---:|---:|---:|---:|---:|
| Pocket | 2,308 | 912 | 1,452 | 9 | 1 |
| Boss | 525 | 240 | 357 | 9 | 1 |

The transfer is local. The **upper** grid still extends extra lines
throughout its own section. Neither a cut through the lower thickness
nor a matching temporary view is needed. There is no proof here for
crossed partitions, rotated parameter axes or curved trimmed contacts.

## Independent comparison

Two cubic tetrahedral FEM solves per actual SolidCraft STEP use 83,700
and 158,460 free unknowns for the pocket, 62,682 and 124,224 for the
boss. Their work changes by 0.148% and 0.126%. The largest full tensor
change across zones is 1.409% and 2.614%. The finer solve is the
reference. Loads and physical points are fixed from the recipe.
Field postprocessing is shared. Geometry discretization, basis and
stiffness assembly are independent.

Each entry below is a percentage. Stress means the norm of the
concatenated full tensor difference divided by the corresponding FEM
norm at 12 sites per zone. The first two zones straddle the joint.
The third is below the exposed part of the lower cap. Individual
singular edge peaks are outside the protocol.

| Part and base grid | Free unknowns | Work gap | Below joint | Above joint | Below free cap |
|---|---:|---:|---:|---:|---:|
| Pocket 12 × 8 | 16,620 | 0.845 | 11.315 | 7.750 | 19.690 |
| Pocket 18 × 12 | 45,738 | 0.331 | 8.259 | 4.108 | 8.815 |
| Pocket 24 × 16 | 97,080 | 0.119 | 6.425 | 5.150 | 2.163 |
| Pocket aligned | 127,212 | 0.041 | 4.662 | 5.201 | 2.303 |
| Boss 12 × 8 | 9,180 | 0.610 | 7.301 | 6.533 | 9.568 |
| Boss 18 × 12 | 24,714 | 0.137 | 10.020 | 8.414 | 3.243 |
| Boss 24 × 16 | 55,368 | 0.041 | 3.714 | 5.953 | 1.663 |
| Boss aligned | 85,500 | 0.076 | 3.264 | 6.265 | 1.555 |

The final nested grids use **23.7% and 35.2% fewer free unknowns**.
The aligned control improves stress just below the joint on both.
Some intermediate errors increase. The counts change spacing and
position relative to the walls, so the three levels do not establish
a convergence rate. No runtime comparison was made.

- The largest final nested displacement gaps are 0.095% and 0.0443%
  or less. The largest von Mises gaps are 3.284% and 2.931% or less.
  Work changes by 0.213% and 0.178% from the middle grid. Changing
  planar quadrature from four to six points changes work by less
  than 3e-10%. Axial quadrature stays at four points.
- Across IGA solves, normalized rigid mode residuals are below 2e-17.
  The nine coordinate-gradient energy checks have relative errors
  below 7e-13. The internal quadratic form agrees with external work
  to within 6e-12 relative. Force, moment and solution residuals
  stay below 2e-11.
- The estimated condition numbers after diagonal scaling of the full
  clamped system are 443k vs 522k on the pocket and 1.545M vs 2.048M
  on the boss, nested vs aligned. The Ritz residuals are below 1e-9.
  These numbers are specific to the grids and basis.

The next discriminating geometry is an opening that crosses the step
footprint. It removes the single intact lower trace assumption. Preserve
the same exact contact checks before admitting a solve.

## Replay

Protocol at `8efe31c45`, independent FEM at `1743a1d75`, IGA at
`3c039e86e`. Use the [prior environments](../strong-coupling-fem/README.md)
with assertions enabled and a fresh directory. The wrapper rebuilds
the offline tools. The recorded run reused equivalent Rust binaries
and launched the solvers in separate processes. The first batch was
interrupted during the pocket control. That control was rerun alone
with unchanged parameters. Mesher numbering can change the last digits.

```bash
bash scripts/experiments/strong_fem/level_faces.sh /tmp/level-replay "$freecad_python"
```

With a fresh extraction of the review bundle, verify the tables and
figure without rerunning the large solves.

```sh
export PYTHONPATH=$PWD/scripts/experiments/strong_fem
python3 -m unittest test_level_faces test_loaded_corner test_leaves
python3 "$PYTHONPATH/level_report.py"
python3 "$PYTHONPATH/level_plot.py"
python3 review.py
```

Compare fields.csv, sites.csv, criteria.csv and levels.svg against
docs/results/level-faces. Work and field gaps are percentages.
Equilibrium, volume, energy and spectral residuals are ratios.
