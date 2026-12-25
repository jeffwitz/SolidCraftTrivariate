# Whole-part development check · 24 December 2026

Use the original owner archive and a Python interpreter that imports FreeCAD
and Part. Supply a new directory. No Rust probe is installed in the checkout.
The script verifies the archive digest before running its measurement code.
It takes the 12 SolidCraft histories for recipe generation from the checkout.
The other 13 parts are 12 synthetic cases and one approximate lateral opening.
All reference STEP files are regenerated in FreeCAD. These are development
checks on known parts, with no held-out or mechanical verdict.

```sh
python3 scripts/replay_corpus25.py CdC_et_corpus_25_pieces_pour_Astra.zip /home/jeff/Code/FreeCAD/.pixi/envs/default/bin/python /tmp/sct-corpus25-run
```

Read `corpus25/raw/complete_parts.csv` in the output directory first.
`coverage.csv` adds per-route diagnostic details. A native pass requires the
last operation to succeed, relative quadrature volume error below 1e-6,
one valid exported solid and zero measured missing and extra material
after frame placement. S7 uses its own two Boolean differences. The check
fails on any lost baseline success, wrong completed body or accepted
negative example. The probes can export the last successful prefix after
a refusal. Never count that file as a completed part.

| Route in isolation | Complete | Refused | Unavailable or untried | Wrong completed |
|---|---:|---:|---:|---:|
| S7 from STEP | 11 | 14 | 0 | 0 |
| Whole recipe, ring planner | 15 | 5 | 5 | 0 |
| Incremental, supplied order | 7 | 6 | 12 | 0 |
| Incremental, blind first | 4 | 0 | 21 | 0 |

The native union goes from 15 to 16 with the chamfer, then to 19 with
three reordered counterbores. The step with two heights passes S7 only.
Local replay used FreeCAD 26.3.0 with OCCT 7.8.1. The supplied baseline
used OCCT 8.0.1. No inference about stiffness or solver admission follows
from this table.

## Physical-height columns

The [opt-in operator](../../capabilities/layered-columns.md) takes the
22 parallel histories in this development corpus. See the [per-part
checks](columns.csv) with volumes in mm³. One native body passed on each
of 21 histories, including the 12 SolidCraft histories. STEP differences
measured zero missing and extra material. All 22 outcomes survived a
quarter turn, translation and doubling, and the six multi-operation bodies
were unchanged on list reversal. The stepped shaft has a level C column
with 512 spans. This is a geometric result with a cost warning.

The additional cases over the native union above are the boss, stepped
shaft and two-height step (22,800 mm³). Retaining the previously checked
chamfer route gives 22 distinct native successes across the 25 histories.
No route selection is automated here. The approximate side opening still
requires a curved intersection. Crossed holes and the collector are outside
the layered class. The separate 44-cell regression supplies planar contours
and does not enter this count.

## Separate crossing histories

[Replay instructions and scope](../../capabilities/transverse-contours.md)
and [volumes in mm³](crossings.csv). These 22 whole parts and their
transformed copies use the dimensions of the review examples. Only the
first two have original SolidCraft command records. The remaining 20
use regenerated histories. The native builder receives no intersection
coordinates or precomputed cells. The `host_step` column comes from
SolidCraft, `reference` from independent FreeCAD operations, and `native`
from the trivariate STEP. The two pairs of differences are measured after
returning the native solid to the original frame. These geometry checks
do not validate a displacement field.

## Original priorities before column assembly

- Nine of the 14 S7 refusals already have a native route. Six are the
  rounded plate, slot, rectangular pocket, two blind holes, through and
  blind holes, and chamfer. The other three are the counterbores.
- Target the boss and stepped shaft together with the two-height step.
  Represent material by height interval, including additions above the
  original stock. Join planar cells on a shared source curve with partial
  interfaces. Check both operation orders and both Boolean differences.
  The [two-sided loop blocker](../../blockers/2026-11-30-two-sided-curved-loops.md) stays open until the local assembly works.
- All unit-height planar witnesses succeed on 21 of 22 layered examples.
  The trace diagnostic covers 12 adjacent pairs across 11 parts. Its other
  pair is two disjoint holes. Only 2 of 48 shared spans have matching
  subdivisions. Samples of parameter affinity and summed interval lengths
  cannot establish exact trace equality, gap-free coverage or 3D assembly.
- Treat the arbitrary arc separately. The repository also has a SolidCraft
  document at `plugins/solidcraft-trivariate/tests/edge-fillet-side-opening.sc`.
  Keep the surrogate fixed for regression. The crossed holes and collector
  need a separate 3D check. The existing crossing routes were not measured.
- Reserve at least 20 unseen layered parts selected independently, including
  at least one quarter with crossing contours between levels. The proposed
  80% target and 2% compliance threshold still need owner approval. Retain
  D8. Verify moment balance, two further refinements and an independent
  FEM comparison before reporting accuracy for the offset pocket.

## Local strong continuity

The owner requires a path to analysis without mortar or Nitsche. The
proposed first class for layered solids uses matching or nested displacement
traces. Geometry and analysis remain separate under D4 and U0.

1. Preserve each shared curve and its oriented source intervals. Check
   complete coverage, exact coincident subfaces and opposing material sides.
   A partial join covers a parameter rectangle on each participating face.
   An arbitrary footprint inside an unsplit face needs its own construction.
2. On each joined region, prove that the actual coarse displacement trace
   restricts into the fine space, including degree, knots and rational
   weights. Identify matching degrees of freedom or eliminate dependent
   coefficients by exact restriction. Check the entire trace after orientation.
   Keep the operation local to the interface. Do not propagate tensor cuts
   across parents or require the [temporary conforming view](../../blockers/2026-12-23-contracting-section-view.md).
3. Resolve the equations together through edges, corners and prescribed
   values. Check for cycles, unintended loss of independent modes and remote
   dependencies. Report the affected parents and constraint depth under
   refinement. If locality or compatibility cannot be established, leave
   the analysis profile unqualified. Never silently change coupling or CAD.
4. Test the assembled physical-height body under rigid motion, affine strain,
   load transfer, force and moment balance, energy and refinement against
   an independent reference. The existing direct Q2 test on a planar junction
   (`axial_load_transmitted_across_a_partial_q2_trace`) is a starting point.
   Neither a local coefficient check nor a planar test qualifies a curved solid.
