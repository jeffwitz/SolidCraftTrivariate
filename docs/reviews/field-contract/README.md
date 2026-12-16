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
Coordinates and masks are lossless. The reader `field_maps.rasters` inverts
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
