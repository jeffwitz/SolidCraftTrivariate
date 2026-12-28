# Two more obstructed SolidCraft layouts

**24 December 2026. Defer the experimental Rust port.** M4 passes the
specified screens. M5 passes on the cycle, work and displacement. Its
opening tensor gap is 13.781% against 10% and the corresponding FEM
check is 5.107% against 5%. The primary result near those openings is
inconclusive. The [short-wall study](diagnostic.md) is exploratory.

[Protocol](protocol.md) and recipes frozen at 61cb1c99f. Pipeline
918628a7e before M5 field solves. A geometric search for planner
overflow identified the two new layouts. No mechanical outcome entered
selection. M5 was an internal repeat. Both retain a four-interface
contraction like M. The number of through openings and the native graphs
are different. This is a finite test of the existing transfer rule.

## Geometry

Rebuilt each recipe independently with SolidCraft CLI and the native
bridge planner. The trivariate builder reads sketch data only. FreeCAD
OCCT checked one valid solid on each side, equal boxes and zero measured
material volume in both Boolean differences. All original spans were
classified regular. The [checks](geometry.log) include the finite
conforming adapter refusal and an incidence cross-check.

| Case | Stock mm | Holes | Parents | Spans | Interfaces | Volume mm³ | Interface walk | Return map |
|---|---|---:|---:|---:|---:|---:|---|---|
| M4 | 136 × 116 × 16 | 2 | 8 | 15 | 9 | 229344 | 4, 6, 5, 3 | 15t/32 |
| M5 | 200 × 116 × 16 | 3 | 12 | 25 | 14 | 341304 | 7, 8, 6, 5 | 35t/64 |

Each walk uses opposite sides of each traversed parent. Exact composition
of the oriented affine maps gives the displayed return map on [0,1].
The last partial endpoint supplies a positive seed, with infinitely
many distinct iterates. This proves an obstruction to tensor propagation
on these saved layouts only. No conclusion about alternate decompositions.

## Frozen mechanical results

Clamp the left end and apply 1 MPa towards −Z on the right, totalling
1856 N. Use E=210000 MPa and nu=0.3. As on [M](../contracting-fields/README.md),
the graded Q2 calculation transfers the initial breaks across partial
contacts once, synchronizes whole joins and eliminates remaining trace
constraints strongly. No weak tie, multiplier, CAD repartition or change
to the production solver. The uniform control uses the same elimination.
Every sampled position passes the coordinate and affine gradient checks.

[All 12 runs](independent.csv). Errors are percentages relative to the
independent cubic STEP FEM at 1.5 mm probe sizing. The 2 mm rows test
the reference. Each region uses aggregate relative norms. There are 48
cycle probes on each part and 72 or 108 additional probes near the
openings. No singular edge peak is sampled.

| Case and route | Free DOFs | Work | Cycle u | Cycle tensor | Cycle VM | Opening u | Opening tensor | Opening VM |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| M4 FEM 2 mm | 175626 | 0.015 | 0.020 | 0.198 | 0.141 | 0.017 | 3.583 | 1.088 |
| M4 transfer | 54054 | 0.557 | 0.600 | 3.451 | 2.056 | 0.550 | 7.606 | 3.915 |
| M4 uniform | 82740 | 0.399 | 0.410 | 3.254 | 2.079 | 0.381 | 6.443 | 3.013 |
| M5 FEM 2 mm | 248181 | 0.031 | 0.047 | 0.275 | 0.133 | 0.033 | 5.107 | 1.336 |
| M5 transfer | 91539 | 0.509 | 0.346 | 2.626 | 1.624 | 0.470 | 13.781 | 4.432 |
| M5 uniform | 137277 | 0.499 | 0.416 | 2.930 | 1.772 | 0.466 | 11.184 | 4.287 |

Fine FEM sizes are 252486 and 425280. Work changes of 0.465% and
0.404% from (4,3) to (6,3) pass. Quadrature changes at (4,3) are
below 3e-8 percent. Maximum relative volume and force-size errors
are below 3e-14. Normalized force and moment residuals are below
2e-10. The uniform control also misses the M5 opening tensor screen.
The direct comparison uses unequal counts and does not establish
superiority. In the CSV, variation is the work difference with the
(4,3) 8-point run relative to the current run. Side columns are in
walk order. VM denotes von Mises stress.

## Supplemental diagnostic on M5

Six sites on the left end wall of the first opening (x=18.87 mm,
zero-based indices 60 through 65) account for 66.60% of the original
squared tensor difference around the openings. The corresponding
share is 83.32% for the larger uniform control. This localizes an
error that a global work comparison would miss.

The [additional diagnostic](diagnostic.md) at 94bc7a489 targets all
four hole walls at most half the thickness in length. In the cubic
FEM comparator, retain the original targets and additionally cap
those walls and their edges at 0.9 mm (614673 free DOFs). In IGA,
bisect intervals close to their endpoints twice, synchronize whole
joins and then transfer across partial joins once.

| Against additional cubic mesh | Work | Cycle tensor | Opening tensor | Opening VM | Six-site tensor |
|---|---:|---:|---:|---:|---:|
| Original 1.5 mm cubic | 0.035 | 0.173 | 1.452 | 0.785 | 2.668 |
| Uniform | 0.534 | 2.943 | 11.601 | 4.188 | 35.787 |
| Transfer | 0.544 | 2.643 | 14.253 | 4.374 | 39.429 |
| Transfer with short-wall refinement | 0.278 | 1.635 | 6.729 | 2.611 | 9.668 |

[Both FEM comparators](short-wall.csv) support a similar improvement.
Against the original reference the opening tensor discrepancy drops
from 13.781% to 6.666%. The [footprint](footprint.csv) shows the cost.
21 of 25 original spans on 8 of 12 parents receive additional analysis
knots. Section elements rise from 1062 to 7429 and the full free count
from 91539 to 628593. Neither parent geometry nor topology changes.
The partial pass terminates, but whole-join synchronization and tensor
products can still spread local refinement widely.

For the large diagnostic only, symmetry about the midplane permits
odd in-plane displacements and even transverse displacement under this
uniform transverse load and full end clamp. Project the full matrix onto
this subspace (299330 unknowns), reconstruct the complete vector and
evaluate the residual on all free equations (2.88e-10 relative or less).
On the smaller M5 (4,3) grid, a separate check against the unreduced
solution differs by less than 1e-10 relatively on work, displacement
and tensor norms. The diagnostic does not change primary results.

## Replay

Use SolidCraft CLI and the Python environments from the [first
comparison](../strong-coupling-fem/README.md). Local stages used the
prior offline Rust tools from unchanged sources. The wrapper rebuilds
those tools, recreates both parts and runs the stages in sequence.
Provide a fresh output directory and the Python interpreter importing
FreeCAD and Part. Mesher numbering can affect the last digits.

```sh
bash scripts/experiments/strong_fem/independent.sh /tmp/independent-replay "$freecad_python"
```

For a data-only replay from the archive use the following commands
from the extracted directory with the solver environment active.

```sh
src=scripts/experiments/strong_fem
python3 "$src/independent.py" report M4 M5
python3 "$src/short_wall.py"
PYTHONPATH="$src" python3 visual.py
```
