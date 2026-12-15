# How many solves does adaptive THB need?

The [standard schedule](../capabilities/physical-grid.md#terminal-solves-and-swept-wall-prediction)
skips a pilot when its grid is already terminal. The optional
`--thb-schedule predict` uses swept-wall curvature to choose a deeper
starting grid. These are separate changes. Only the first reproduces
the previous adaptive field in this replay.

## Same crossed cut, two choices

| Schedule | Volume orders | Final free DOFs | Calculation (s) | Full command (s) | Final indicator |
|---|---|---:|---:|---:|---:|
| [Prior diagnostic](thb-moments.md) | 6, 6, 6, 6, 16 | 80,469 | 191.30 | 206.80 | 0.12514 |
| Adaptive | 6, 6, 6, 16 | 80,469 | 139.95 | 155.12 | 0.12514 |
| Predict | 6, 16 | 68,424 | 87.96 | 102.38 | 0.21155 |

Each time is a single wall-clock observation on the same Core Ultra 5
228V workstation, using LP64 MKL with three threads and one OpenBLAS
thread. The calculation includes all pilots, integration and marking.
The command includes feature replay, certification, startup and output.
Independent checks and plotting are outside those times. The old
terminal pilot took 40.78 s through its equilibrium check. Timing
variation also contributes to the difference between complete runs.

Engineering criteria recorded at `e2efe30a`, execution at `b01a2b8d`
on the [same feature and job](../results/crossed-localization/inputs.zip)
with five allowed levels, 90,000 free displacement components and face
order 16. The solver selected the cells before reading any comparison
data. Both solutions hit the depth limit. Neither indicator established
stability, and neither is a bound on the error at the maximum.

### Eliminate a redundant solve

Pilots at depths two, three and four marked 87, 171 and 395 cells.
The next depth could not refine again. Going directly to order 16
preserved all marked regions, 39,300 leaves, 652,963,840 volume
samples, and both peak stations on the 0.5 mm profiles. Compared
with the native moments replay, the largest coefficient difference
was 1.10 × 10⁻¹³ mm. Relative energy changed by 1.78 × 10⁻¹⁵.
The largest von Mises difference across both inspection rasters
was 4.13 × 10⁻¹³ MPa or less.

A final order-six solve would still be useful as an integration
diagnostic. Use `--thb-schedule check-order` to retain it. If support
selection changes with order, a fixed-space test requires freezing
the extension separately. The default tests budget on the actual
terminal space. A change of quadrature can move a grid across the
budget boundary.

### Predict the initial hierarchy

The swept-wall detector built four nested transverse levels. The
first solve used 58,110 free DOFs and selected 78 leaves by equilibrium
imbalance. The final union with the curvature bands had 28,377 leaves
and 347,099,136 volume samples. Transverse refinement leaves the axial
spacing unchanged. Its higher residual indicator is one reason to
keep full spatial adaptation available even when both sampled peaks
appear accurate.

| Total time by stage (s) | Volume | Boundary | Assembly and constraints | Linear systems | Remaining work |
|---|---:|---:|---:|---:|---:|
| Adaptive | 32.28 | 4.22 | 19.96 | 68.44 | 15.06 |
| Predict | 18.11 | 2.04 | 10.04 | 45.27 | 12.50 |

Remaining work includes preparing the grid, assigning supports,
evaluating wall stresses and computing the indicators. No intermediate
linear solve used relaxed tolerances.

## Check the predictive field

The independent P2 FEM with local P3 enrichment has **995,340 free
displacement DOFs**. Its [P5 calculation](../results/crossed-localization.md#fem-convergence-and-failures)
took 105.78 s from a prepared mesh and 107.13 s for the full command.
Mesh generation is excluded. These measurements do not rank the solvers.

| Section Y (mm) | Depth (mm) | Predict, 68,424 DOFs (MPa) | FEM, 995,340 DOFs (MPa) | Profile L² difference | Distance between maxima (mm) |
|---:|---:|---:|---:|---:|---:|
| −19.4705 | 0.5 | 6.5619 | 6.5930 | 0.485% | 0.000 |
| −14 | 0.5 | 6.4504 | 6.4718 | 0.542% | 0.052 |
| −19.4705 | 1 | 4.9931 | 4.9687 | 0.491% | 2.893 |
| −14 | 1 | 4.7722 | 4.8006 | 0.631% | 0.107 |

At 0.5 mm both calculations select the same tip on each section.
Zero separation means the same sampled station. At 1 mm on the first
section the competing lobes exchange order. The FEM location failed
its own convergence test and remains excluded under the [original
criteria](../results/physical-thb-protocol.md). The small difference
in peak magnitude does not settle the location.

On the two 0.05 mm inspection rasters the maxima are separated by
0 and 0.255 mm. The relative energy difference from FEM is 0.545%.
The relative algebraic residual is 9.62 × 10⁻¹⁴ and the relative force
imbalance 2.62 × 10⁻¹². Holding the order-16 extension fixed, an order-10
replay changes energy by 0.000375% and the four profiles by at most
0.115% in discrete L². The peak over the entire body remains open.

[Predictive field](thb-schedule/prediction.json.gz) ·
[Profile, raster and integration checks](thb-schedule/comparison.json) ·
[Run records](thb-schedule/runs.json)

## Second geometry

The [filleted tutorial pocket](../rtd/how-to/refine-physical.rst) has
30,276 free DOFs at depth one. Its initial grid already reaches that
limit. One order-eight solve took 15.74 s (17.25 s for the command)
against the prior 24.93 s (26.70 s) with an extra order-six solve.
The final coefficients were identical. This checks terminal scheduling
on a spatial seed. It does not qualify transverse prediction there.

## Reproduce

From the repository root, use the [same build and LP64 environment](thb-moments.md#reproduce).
For this historical configuration, set `SCT_THB_DIRECT=mkl` and `SCT_THB_THREADS=3`. Set `A` to a new directory and
`FEM` to the directory of the [five archived observations](../results/physical-thb/fem.sha256).

```bash
export PYTHONPATH="$PWD/scripts:$PWD/scripts/experiments:$PWD/scripts/experiments/crossed_localization"
mkdir -p "$A"
unzip docs/results/crossed-localization/inputs.zip -d "$A"
for mode in adaptive predict check-order; do
    /usr/bin/time -v -o "$A/$mode.time" python3 scripts/solve_native.py \
        --engine rust --model "$A/feature.json" --job "$A/job.json" \
        --adaptive-thb --thb-schedule "$mode" --thb-levels 5 \
        --max-dofs 90000 --output "$A/$mode"
done
digests="$PWD/docs/results/physical-thb/fem.sha256"
(cd "$FEM" && sha256sum -c "$digests")
cp "$A"/{feature,job}.json "$A/predict/"
python3 - "$A/predict" "$FEM" "$A/verification" <<'PY'
from functools import partial
from pathlib import Path
import sys
import physical_thb
from adaptive import study
kernel = Path('target/release/examples/physical-grid-cells').resolve()
physical_thb.integrate = partial(physical_thb.integrate, kernel=kernel)
study(*map(Path, sys.argv[1:]))
PY
```

The check reuses the native moment evaluator for both orders and the
existing fixed-extension study. It consumes the two solutions only
after the predictive grid and its coefficients have been written.


## Integration checks

At `1f19e8f2` the 32 physical-space tests passed, including transformed
copies of 50 seeded bends, budget recovery, an order-sensitive early
stop and direct comparison with the diagnostic schedule. Both integration
targets passed, including 251 recipe replays. The diagnostic CLI reproduced
the final tutorial coefficients with volume orders six then eight.

```bash
PYTHONPATH=scripts:scripts/experiments python3 -m unittest discover -s tests -p 'test_physical*.py' -v
make check CARGO_DEV_TARGET_DIR="$PWD/target"
make check-published-geometry
```
