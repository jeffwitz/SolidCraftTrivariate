# Two cuts and one internal join

These are display samples for the [field contract](../../rtd/reference/field-contract.rst).
Use the [replot instructions](../../rtd/how-to/check-field-contract.rst)
to work with the numbers independently of a CAD application.
The new illustrations diagnose specific solutions of the archived problem.
They do not define new validation thresholds or replace the published FEM
[convergence checks](../../results/crossed-localization.md).

## Coordinates and quantities

| Array group | Coordinates | Entries |
|---|---|---|
| `section0` and `section1` | `[row, column]` at `(x[column], y, z[row])` in mm | `f` FEM, `native` fitted rational native degree, `enriched` fitted rational with minimum degree two, `polynomial` fitted polynomial with selective C¹, `q` uniform immersed field, `adaptive` adaptive immersed THB |
| `seam` | `[row, column]` at `(s,t) = (column + ½, row + ½) / 192` | `native`, `enriched` and `polynomial` each have two traces, suffixed `A` and `B`. The other fields are `f` and `adaptive` at the same positions. |

Stresses are direct von Mises scalars in MPa. All section fields use the same
material mask. NaN denotes an excluded position. The section evaluator
locates each included point on the native rational geometry by Newton
iteration, checks the forward map and differentiates each fitted field
there. Where a point belongs to several fitted charts the first successful
inverse supplies one trace. The seam image deliberately requests *both*.
Each pair of face samples agrees in position to 2 × 10⁻¹⁰ mm or better.
The common locations allow a signed difference of scalar values. This
quantity differs from a norm of the stress tensor difference.

The archive contains first differences along both raster axes, rounded
before differencing to 10⁻⁴ MPa on the sections and 10⁻⁵ MPa on the seam.
Coordinates, masks and each full raster maximum are lossless. The reader `field_maps.rasters` inverts
the differences and restores excluded samples. These grids cannot recover
the displacement coefficients or determine stresses away from the sample
points. The transverse THB close-ups are evaluated directly from the
[stored coefficients](../../results/physical-thb/result.json.gz).

## Provenance and resampling

The [geometry and load](../../results/crossed-localization/inputs.zip)
are unchanged. The fitted polynomial replay used `ae67954d` with the
original order 16. The [rational trials](../../blockers/2026-12-15-crossed-load-residual.md)
are archived experiments with displacement coefficients, including the
penalty on traction. The [adaptive field](../../results/adaptive-grid/result.json.gz)
is the recorded physical hierarchy. The reference mesh and solution
come from the [crossed-cut study](../../../scripts/experiments/crossed_localization/README.md).
The physical uniform and FEM samples use its P5 section files. The seam
uses a new direct evaluation of the same P5 FEM solution.

Regenerating the samples requires the historical work directories.
Replotting the supplied archive does not. For a full replay set
`RATIONAL` to the directory containing `feature.json`, `job.json`,
`native-balanced1.0-rail-smooth8.json` and `balanced1.0-rail-smooth12.json`.
Set `FEM` to the NGSolve study directory with `P5-cut0.npz`, `P5-cut1.npz`,
`P5.npy` and `L5.msh`. Use the environment of the original FEM study
with Matplotlib. The script checks historical inputs against embedded
digests and the [section manifest](../../results/physical-thb/fem.sha256).
It checks the fitted solve's profile, order, dimension and native domains.

```bash
export PYTHONPATH=scripts:scripts/experiments
export MPLBACKEND=Agg
python3 scripts/experiments/crossed_localization/field_maps.py \
  build/field-contract/samples \
  --sample "$RATIONAL" "$FEM" build/field-contract/fitted/result.json \
  --pack build/field-contract/stress-views.npz.xz \
  --images build/field-contract/figures
```

The checked-in images use the unrounded samples. A rerender from the
portable archive may differ by one colour bin near a palette boundary.
No display interpolation or averaging enters the original profile checks.

## Chart-local diagnostics

**These two initial vectors miss the projected residual target.** They are
stored as `raw_base` and `raw_thb` in the sections. Append `A` or `B` for
one-sided values in the seam. They are deliberately absent from the table
of accepted profile checks. These are fitted *polynomial* fields. The
rational charts in the main comparison use different bases.

The diagnostic used the same archived geometry, supports, material and
traction. In a working copy of the job we set `order` to 6 and
`plan.max_cells` to 40960. Both runs used `--certified auto`. The coarse
space has one polynomial Q2 per initial chart. The refined trial used
`--subdivisions 4 --thb 11 -16.73525 30.5 80469`. This places the focus
at the centre of the two observation windows. It uses no FEM field.
The target is advisory. See the [two-level contract](../../capabilities/local-thb-q2.md).

| Q2 trial | Integration cells | Scalar evaluation nodes | Free displacement components | Relative projected residual of the initial vector |
|---|---:|---:|---:|---:|
| C⁰ | 622 | 7,617 | 20,703 | 2.05913 × 10⁻¹¹ |
| Chart-local THB | 39,808 | 358,215 | 80,472 | 1.76162 × 10⁻¹⁰ |

The ordinary C⁰ solve reached the 20,000-iteration limit. The initial
chart-local THB command was interrupted without a result (exit 143).
A separate offline diagnostic at `ae67954d` retained the native Rust
assembly K, load f and constrained lift C. It formed CᵀKC component
by component with SciPy and used the existing `sparse_spd` direct solver
(MKL) on the upper triangle to obtain a starting vector v. The published
residual is ‖Cᵀ(f − KCv)‖₂ / ‖Cᵀf‖₂, recomputed by the Rust solver on
the full system. Both values exceed 10⁻¹². The C⁰ correction also hit
20,000 iterations. The THB correction was stopped after more than 5,000
iterations without a certified result. Its recursive residual cannot
replace the full check. No stopping threshold was relaxed.

The diagnostic panels show Cv **before** iterative correction. For each
chart the fine cells are ordered lexicographically in the three parameters.
We joined nodes via the oriented face pairs, numbered the first occurrences
and checked exact agreement of the reconstructed scalar adjacency with
the nonzero block pattern of K. We then differentiated the fine Q2 field
at the same physical raster positions and face stations as above. The
endpoint rule takes the interior derivative of the selected span.

The portable grids allow inspection of these failed states without
distributing the multi-gigabyte operators. The normal CLI does not export
failed iterates. To repack the diagnostic grids with a fresh sampling,
supply `--trials C0.npz THB.npz` with the respective `section0`, `section1`,
`A`, `B` arrays and the `free` count. The ordinary `--sample` command by
itself only reconstructs the six-field comparison and the physical THB views.
