# Strong displacement traces on the PR 335 bodies

**Offline study · 24 December 2026.** A shared displacement field works
on the stored column geometry without a weak tie or a propagated volume
partition. It requires a change of basis at the seam. The ordinary rational
Q2 traces cannot just be identified. No production solver has changed.

## What was checked

The [primary protocol](protocol.md) was committed at `96726aa1a` and the
implementation at `5f40550af` before the internal repeat. All geometry
was already known. The [method](method.md) explains the exact subface
identities, independent nodal modes and local extension. The [per-body
checks](base/traces.csv) include a quarter-turn, translation and doubling
of every body, with and without a single local planar bisection.

On the 22 originals with one element per native span there are 299
interface rectangles. The direct rational Q2 test flags 72 of them.
69 have different denominator shapes and 3 fail the nested-break test.
All 22 parts have at least one such interface. Reusing the incoming
weights independently would be unsafe even though both CAD sides agree.

All 299 interfaces pass with shared piecewise rational traces. The same
holds across the 22 transformed copies and the local perturbations. Each
perturbation replaces one planar element by four. Including that element,
two to four elements change and none are farther than one face away.
Five damaged inputs were rejected. These finite checks give no bound
on repeated refinement or the general cost of added trace nodes.

## Independent load reference

Use the frozen cubic FEM at 0.85 mm probe resolution on the original
SolidCraft STEP, with the same bottom stock and remaining loaded pad.
[Diameter](references/diameter-fem-probe-0.85.json) and
[chord](references/chord-fem-probe-0.85.json) are retained from the
[earlier comparison](https://github.com/jeffwitz/SolidCraftTrivariate/blob/6342d235956e0929669ab337ef06b680d5d430ef/docs/results/cross-step/README.md).
The current STEP files reproduce the original bytes after normalizing
the product and file names. There was no new meshing or FEM run.

Clamp the left end. Load only the remaining top with 1 MPa towards
negative z. Work is the force-displacement product in N mm. Displacement,
stress tensor and von Mises columns are the worst **group** errors across
the same 32 physical probes. They do not measure edge peaks. The old
aligned-footprint study used a different CAD partition and meshing policy.
Its n=4 nested work was 3.114799 and 2.984386 N mm, respectively.
The independent FEM values are 3.120705 and 2.988955 N mm.

### Final n=4 comparisons at order 8

| Grid | Case | Free DOFs | Work | Work gap | Last change | Displacement | Stress | von Mises |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| base | diameter | 27483 | 3.097761 | 0.74% | 0.85% | 0.96% | 10.39% | 5.32% |
| base | chord | 34125 | 2.963325 | 0.86% | 0.97% | 1.10% | 8.57% | 4.78% |
| local | diameter | 79119 | 3.100603 | 0.64% | 0.57% | 0.90% | 6.15% | 3.22% |
| local | chord | 98349 | 2.969275 | 0.66% | 0.56% | 1.02% | 5.68% | 4.25% |

**Primary screen: 53/54 mechanical checks pass.** The stress tensor
above the bore on diameter misses its 10% limit. The chord case passes
all 27 checks. The [primary results](base/mechanics.csv) and [original
gate decisions](base/gates.csv) retain that miss.

**Follow-up: 54/54 mechanical checks pass, one locality failure.** The
[additional protocol](local-protocol.md) at `963b7453b` marks the walls
and both sides of the height change, then adds a single ring of neighbors.
Each selected planar element is quartered once. This lowers the upper arc
stress error on diameter to 6.15%. The maximum relative work change with
quadrature order is below 2e-11. The [mechanical gates](local/gates.csv)
include axial and rotational balance, free residual, rigid modes and affine
energies. Each [grid row](local/mechanics.csv) carries a separate `proper`
decision for the selected subset.

| Case | n=2 selected | n=3 selected | n=4 selected |
|---|---:|---:|---:|
| Diameter | 41/44 | 73/99 | 105/176 |
| Chord | **52/52** | 90/117 | 128/208 |

The 32 initially selected elements on the coarsest chord grid reach all
52 with their immediate neighbors. No trace condition forces a remote
split. The marking rule itself covers the whole plane in that case.
At n=4 the number of free unknowns grows by about 2.88 times on both
parts. The final work gap is larger than in the earlier pilot, even with
more unknowns. The chord work also decreases slightly from n=2 to n=3
in the follow-up. These grids do not form a nested convergence sequence.
The last change is only the prescribed stability check.

**Decision.** Retain the shared trace construction for further tests.
Keep automatic marking experimental. Compare error per unknown against
a fixed budget on independently selected geometry before adopting a
refinement default. This study covers two elastic load cases. It does
not qualify all 22 solves, the separate 25-part corpus or a host solver.

## Reproduce

From the repository root, build the original bodies and two independent
CAD references with [the PR 335 procedure](../../capabilities/transverse-contours.md).
Keep the output names. The solver needs NumPy, SciPy and CVXOPT with
CHOLMOD. The recorded environment was Python 3.12.3, NumPy 2.5.5, SciPy
1.18.1 and CVXOPT 1.3.3. The CAD interpreter needs FreeCAD and
`solidcraft-cli` on PATH. Use new output directories.

```sh
cargo build --offline --locked --profile iter --example layered_section -j7
"$FREECAD_PYTHON" scripts/check_transverse_contours.py target/iter/examples/layered_section /tmp/sct-crossing-check
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 scripts/experiments/native_traces/run.py /tmp/sct-crossing-check /tmp/sct-primary
python3 scripts/experiments/native_traces/run.py /tmp/sct-crossing-check /tmp/sct-local --local
```

Run the last two commands independently. Both write CSVs before exiting
nonzero on a missed gate. Compare against [base](base/) and [local](local/).
A changed CAD file or FEM digest stops the comparison. The first run
also performs the local single-element perturbations and negative controls.
The saved primary CSVs were reproduced byte for byte with the final solver.
