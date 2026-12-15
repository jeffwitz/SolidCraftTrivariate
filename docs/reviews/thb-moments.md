# Physical THB replay after fusing the volume rule

Engineering check on the [existing automatic study](../results/adaptive-grid.md)
and [transverse study](../results/physical-thb.md). Acceptance checks were
recorded in `0dd3c90f` before the new runs. Implementation `2d38a17b`.
No change to the original studies, geometry, stopping criteria or solver.

## Work per field

| Field | Free displacement DOFs | Original calculation (s) | New calculation (s) | Original command (s) | New command (s) |
|---|---:|---:|---:|---:|---:|
| Transverse THB | 65,970 | 288.39 | 50.57 | 303.13 | 65.74 |
| Automatic THB | 80,469 | 767.53 | 191.30 | 782 | 206.80 |

Single observations on the same Intel Core Ultra 5 228V workstation.
Each solve starts from the original feature and job. The calculation
includes all marking passes and equilibrium checks. The command also
includes native replay, certification, process startup and output.
Each solve rebuilds the hierarchy and all quadrature from the inputs.
Only the subsequent field comparison reads the archived FEM samples.
The two histories do not have the same resolution. These observations
cannot establish speed or accuracy on other hardware or cases.

## What changed

* Python prepares the original chart-wise composite Gauss nodes, weights
  and one-dimensional basis tables. The Rust helper contracts the
  homogeneous geometry once per tensor line, checks each mapped point
  and accumulates its 125 physical moments directly into its current
  leaf. Four or fewer deterministic groups reduce in a fixed order.
  This removes sorting, tensor intermediates per point and repeated
  passes over the coordinates. Boundary integration stays in NumPy.
* The adaptive loop retains unscaled geometry samples for the panel
  estimates within a single call, up to 128 MiB. Leaf ownership and
  mapped panel lengths are recomputed at each level. The final pass
  recomputes all moments at the requested order.
* On a level, a tensor Q2 function couples only to neighbours at offsets
  in {−2, −1, 0, 1, 2}³. Each orientation has a unique base-five index.
  The central block and one of each opposite pair give 63 slots per
  node. At one fixed local basis index, different cells give different
  global rows. Direct accumulation in these slots therefore retains
  contributions from every incident cell. Mirroring recovers the full
  symmetric matrix, then extraction and constraints act on 3×3 blocks.
  Fragmented levels with more than 80,000 indexed nodes use the existing
  coordinate scatter to bound the dense workspace. The elasticity
  integrand, support test and direct solver are unchanged.

## Automatic solve

| Pass | Order | Free DOFs | Volume (s) | Boundary (s) | Assembly and constraints (s) | Linear solve (s) |
|---|---:|---:|---:|---:|---:|---:|
| Pilot 1 | 6 | 42,849 | 1.21 | 1.01 | 2.91 | 11.54 |
| Pilot 2 | 6 | 51,720 | 1.40 | 1.03 | 3.88 | 16.08 |
| Pilot 3 | 6 | 58,797 | 1.91 | 1.39 | 5.11 | 18.46 |
| Pilot 4 | 6 | 80,469 | 2.80 | 1.32 | 8.14 | 28.31 |
| Final | 16 | 80,469 | 28.69 | 1.33 | 8.93 | 26.65 |

Read the stage times from `commands.json`. The unlisted time includes
the initial grid, pilot lattices, mechanical indicators and marking.
Do not add cumulative timestamps to stage times. Linear solves now
account for about 53% of the automatic calculation. The final
order-16 pass alone would omit the work needed to select its grid.

## Regression checks

The replay keeps the same ordered lists of marked cells and split factors,
sample counts, free dimensions and termination reason. The automatic loop
still ends at its depth limit. The two 0.5 mm peak locations for each
solution remain on the same stations as in its own archive.

| Field | Max coefficient difference (mm) | Relative energy difference | Max von Mises difference on either section (MPa) | Residual | Relative force imbalance |
|---|---:|---:|---:|---:|---:|
| Transverse THB | 2.06e-14 | 2.15e-14 | 1.62e-11 | 8.21e-14 | 2.43e-12 |
| Automatic THB | 3.92e-13 | 1.62e-14 | 6.61e-12 | 1.05e-13 | 4.07e-12 |

The independent comparison uses the [same five files](../results/physical-thb/fem.sha256)
from the previously solved P2 FEM with local P3 enrichment and 995,340 free
displacement DOFs. It re-evaluates the actual physical THB field after
each solve, with no smoothing. The original qualification limits on both
sections still hold. This leaves the global peak and convergence of the
competing maxima on the 1 mm trace open.

## A second geometry and the solver choice

The [filleted pocket](../rtd/how-to/refine-physical.rst) at depth one
uses 30,276 free DOFs, a pilot at order six and a final solve at order
eight. The two runs retained the same 9,436 leaves and 30,903,808 final
volume samples. The maximum difference in the displacement coefficients
was 3.30 × 10⁻¹⁸ mm or less.

| Backend | Combined linear solve time (s) | Calculation (s) | Final relative residual |
|---|---:|---:|---:|
| SciPy SuperLU | 75.99 | 93.28 | 3.68 × 10⁻¹⁴ |
| Optional LP64 MKL | 8.84 | 24.93 | 2.47 × 10⁻¹⁴ |

This is a compatibility check with both solvers. Integration tests were
also running during the SciPy call, so the timings do not isolate the
effect of the backend. Both runs stopped at the requested depth.

## Reproduce

Use the [automatic replay environment](../results/adaptive-grid.md#reproduce),
including the same optional LP64 MKL installation, three MKL threads,
one OpenBLAS thread and the unmodified archived inputs. Choose an empty
`A` directory. The optional verification step uses the existing FEM arrays
in `FEM` after completion.

```bash
cargo build --release --locked --offline --example physical-grid-cells
export PYTHONPATH="$PWD/scripts:$PWD/scripts/experiments"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=3 MKL_THREADING_LAYER=GNU OMP_NUM_THREADS=3
export SCT_THB_DIRECT=mkl SCT_THB_THREADS=3 SCT_THB_MOMENTS=rust
mkdir -p "$A"
unzip docs/results/crossed-localization/inputs.zip -d "$A"
for mode in transverse automatic; do
    extra=()
    if [ "$mode" = automatic ]; then extra=(--adaptive-thb --max-dofs 90000); fi
    /usr/bin/time -v -o "$A/$mode.time" python3 scripts/solve_native.py \
        --engine rust --model "$A/feature.json" --job "$A/job.json" \
        --thb-levels 5 "${extra[@]}" --output "$A/$mode"
done

digests="$PWD/docs/results/physical-thb/fem.sha256"
(cd "$FEM" && sha256sum -c "$digests")
for mode in transverse automatic; do
    python3 scripts/experiments/crossed_localization/thb.py \
        "$A/$mode/result.json" "$A/job.json" "$FEM" "$A/$mode/profiles"
done
```

The unchanged archived outputs are
[transverse](../results/physical-thb/result.json.gz) and
[automatic](../results/adaptive-grid/result.json.gz). For an integration
control, set `SCT_THB_MOMENTS=numpy` and use a fresh output directory.
This changes only the volume rule implementation. The scatter and independent
energy checks are in `tests/test_physical_moments.py`.
