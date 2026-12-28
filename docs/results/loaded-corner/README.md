# Loading the cells that need a second closure pass

**24 December 2026 · Offline experiment.** Both plates passed the
[frozen checks](protocol.md) against cubic FEM on the actual SolidCraft
STEP. Use recursive bisection first on this class of plates. Keep
[bounded completion](../local-leaves/closure.md) for crossings left
after the first strip. The test deliberately uses independently sized
neighbours to exercise that stage. Neither geometry requires this sizing
policy. The default Rust and host paths are unchanged.

[Geometry](geometry.log) · [All runs](comparison.csv) ·
[Thresholds and results](checks.csv) · [Physical probes](probes.csv)

## What entered the second pass

The earlier two to four opening examples needed only one strip pass.
M7 and M8 each have **one through opening** in a 104 × 82 × 16 mm
plate. Both are selected by tensor view overflow. The recipe produces
four native parents and 11 regular spans. The oriented contraction
factors are 9/16 and 17/32. The original propagation overflows on
both. SolidCraft CLI generated a separate host STEP for each plate.
OCCT found one valid solid on each side, matching boxes, 127,040 mm³
volume and zero measured missing and extra material. All changes below
are to the analysis partition.

At 1 mm, ordinary bisection still needed just one strip pass. On the
same initial grid, independently rounding each marked leaf's required
subdivision counts upwards creates crossings. On **both** plates,
repeating the simple strip takes three modifying passes. The hybrid
uses one strip pass followed by one finite completion. The first
strip and its input are identical for this pair of methods.

| Plate | Initial | Marked | After strip | Cells entering completion | Final |
|---|---:|---:|---:|---:|---:|
| M7 | 510 | 1,011 | 1,285 | 4 | 1,318 |
| M8 | 498 | 1,010 | 1,320 | 2 | 1,350 |

![Actual partitions and activated cells](detail.svg)

Restrictions and contact checks use rational arithmetic on the
quantized input. The original strong Q2 elimination checks trace
identity over each overlap and uses a common thickness grid.
No Mortar, Nitsche, penalty or additional multipliers are used.
The largest numerical affine reproduction discrepancy was 2.85e-14 mm
or less. Continuity of displacement does not imply continuous stress.

## Bending against independent FEM

Clamp x=0. Apply 1 MPa towards −Z on x=104 mm for a total of 1,312 N.
Use E=210,000 MPa and ν=0.3. Each method sees the same sites. There
are 48 cycle and 48 opening probes on each plate. The separate active
group has two depths per cell entering the 1 mm completion. Its
[8 M7 points](M7.active.json) and [4 M8 points](M8.active.json) were
fixed before the solves. M8 is a reserved mechanical repeat with the
same topology and a displaced U. Both geometries and cell counts were
known. The FEM mesher receives the host STEP and physical size targets.
The solvers share the prescribed material and field postprocessing.

The following entries are relative percentages at 1 mm. Each stress
column uses the norm of the concatenated full tensor differences divided
by the corresponding FEM norm. Max displacement is the largest of the
three group errors. The last column compares the two FEM meshes at the
active sites and indicates reference sensitivity.

| Plate | Work | Max displacement | Cycle stress | Opening stress | Active stress | Active FEM difference |
|---|---:|---:|---:|---:|---:|---:|
| M7 | 0.310 | 0.359 | 4.749 | 2.130 | 1.845 | 0.887 |
| M8 | 0.264 | 0.300 | 2.982 | 2.915 | 1.736 | 1.023 |

The short-wall references have 284,850 and 273,120 unknowns.
The coarser cubic checks have 206,004 and 201,174. Across groups
their stress differences stay below 1.56%. The largest hybrid von
Mises gap is 1.946% or less. Work changes by 0.058% and 0.051%
from 2 to 1 mm. The 8 to 12 point quadrature changes are below
2e-9%. Relative volume, force, load, moment and IGA residuals are
below 3e-11. All 74 recorded checks passed. They concern two plates,
with few active sites and no edge peaks. Small differences between
methods at those sites are below the observed reference sensitivity.

## Cost of the bounded pass

Counts are full free unknowns before symmetry. Width is the largest
number of nonzeros in one planar extraction row. κ estimates the
spectral condition number of the diagonally scaled **reduced** stiffness
used for this bending solve.

| Plate | 1 mm marking and closure | Passes | Unknowns | Width | κ / 10⁶ | Active stress gap |
|---|---|---:|---:|---:|---:|---:|
| M7 | Independent counts, hybrid | 2 | 103,467 | 9 | 2.161 | 1.845% |
| M7 | Independent counts, repeated strip | 3 | 101,955 | 10 | 2.137 | 1.874% |
| M7 | Bisection, hybrid | 1 | 87,843 | 5 | 2.064 | 2.186% |
| M8 | Independent counts, hybrid | 2 | 105,987 | 7 | 2.398 | 1.736% |
| M8 | Independent counts, repeated strip | 3 | 104,475 | 5 | 2.396 | 1.731% |
| M8 | Bisection, hybrid | 1 | 89,943 | 7 | 2.272 | 1.756% |

For identical marking the bounded pass adds 1,512 free unknowns
on each plate and increases κ by 1.11% and 0.10% respectively.
Against bisection the increase in κ is 4.68% and 5.58%. These
differences include the change of marking. Bisection costs about 15%
fewer unknowns on these plates. Runtime was not compared.

The [spectral diagnostic](../../../scripts/experiments/strong_fem/stiffness_spectrum.py)
uses extreme Ritz pairs of the scaled operator and its inverse via
the existing Cholesky factor. Both residuals are evaluated against the
scaled forward operator. All are below 1e-9. A dense SVD control checks
the estimator on a small system under nonuniform rescaling. The estimates apply
to this basis and symmetry reduction only.

The next useful test concerns a **change in section through the
thickness**. A partial face between levels needs agreement of both
tangential traces. The planar completion proof with a shared axial
grid does not establish that result. Curved interfaces also remain open.

## Reproduction

[Protocol](protocol.md) at `3c278862a`, solver and sites at
`749bb6cf9`. Use the [prior environments](../strong-coupling-fem/README.md)
with assertions enabled. Stages were run with the existing offline
Rust tools, both geometry audits before the solves, and independent
FEM and IGA processes. The wrapper rebuilds those tools and runs
the stages serially in a fresh directory. Mesh numbering and floating
point order can affect final digits.

```bash
bash scripts/experiments/strong_fem/loaded_corner.sh /tmp/loaded-replay "$freecad_python"
```

From a fresh extraction of the review bundle, the data-only checks are

```sh
export PYTHONPATH=$PWD/scripts/experiments/strong_fem
python3 -m unittest test_loaded_corner test_leaves
python3 "$PYTHONPATH/loaded_report.py"
python3 "$PYTHONPATH/loaded_plot.py"
python3 review.py
```

Compare comparison.csv, checks.csv, probes.csv and detail.svg with
the copies under docs/results/loaded-corner. The fields and work gaps
are percentages. Equilibrium and eigenpair residuals are ratios.
