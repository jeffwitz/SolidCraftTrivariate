# Analytical checks of the automatic straight-sweep space

**All six cases pass at both orders.** [Freeze](sweep-oracles-protocol.md)
`4bf301f3`, [builder and field](../capabilities/recipe-sweep.md) `ed72e256`,
[experiment](../../scripts/experiments/recipe_hex/sweep_oracles.py) `b77a8512`,
[closed forms](../../tests/references/sweep_analytical.py), JSON scalar fix
`3705f05f`. The latter revision produced the [archive](sweep-oracles/).
The first attempt stopped on each Kirsch JSON write (NumPy boolean). Of the
eight arrays of sites saved before that stop, all reproduce exactly. The
largest relative 2-norm difference of the eight repeated stress fields is
1.29e−13 or less; parallel sparse factors need not be bitwise reproducible.
No thresholds, models or sampling coordinates changed.

## What the tests distinguish

| q12, lengths in mm | Hexes | Free | Same cubic C⁰ count | Energy N mm | Independent check |
|---|---:|---:|---:|---:|---|
| [Torsion R5 H36](sweep-oracles/cylinder-primary.json) | 48 | 5,643 | 7,524 | 0.01767146 | 1.82e−13 relative stress tensor |
| [Torsion R7 H23, reserve](sweep-oracles/cylinder-reserve.json) | 48 | 5,643 | 7,524 | 0.04337204 | 4.62e−14 relative tensor |
| [Kirsch R4](sweep-oracles/plate-primary.json) | 64 | 8,797 | 11,437 | 76.618842 | 0.12533% tensor; 0.01847% at peak station |
| [Kirsch R3.5, reserve](sweep-oracles/plate-reserve.json) | 64 | 8,797 | 11,437 | 75.697742 | 0.13249% tensor; 0.04320% at peak station |
| [Blind floor 4](sweep-oracles/pocket-primary.json) | 88 | 17,415 | 20,898 | 0.02745826 | 538.300888 N upward |
| [Blind floor 2, reserve](sweep-oracles/pocket-reserve.json) | 76 | 15,729 | 18,369 | 0.02638702 | 513.168147 N upward |

* **Torsion is a reproduction test.** The field contains the products xz
  and yz, even on the rational collar. Across q8/q12 the largest relative
  displacement, tensor and energy differences are below 7e−13, 2.52e−12
  and 6.3e−14. The axis has finite volume charts, not a collapsed polar edge.
* **Kirsch tests approximation.** Use the two mandatory pilot dimensions
  on the full square with exact outer tractions, not uniform tensile loads
  on a finite plate. Plane strain fixes every axial component. Report the
  unweighted full tensor norm at 1,728 sites **per plate**, not a volume
  integral. At (0,a), q12 gives 299.9904 and 300.0554 MPa on the two
  charts (reserve 300.0608 and 300.1296), to four decimals in every layer.
  The worst difference from 300 is below the 3% limit. Retain all eight
  one-sided values. This checks a known stationary point, not localization
  of the numerical maximum. A correct C⁰ trace does not equate stresses.
* **Blind cuts test the loaded surface.** Reactions match 576−πab N to
  relative 5.5e−15 or better. The floor is not under pressure. No local
  stress reference here. The axial C¹ rule stops across the floor station.
* **Numerics.** Maxima across twelve systems: relative volume 7.11e−15,
  free residual 5.31e−13, force balance 2.87e−14, work identity 4.35e−14,
  relative q8/q12 energy change 7.85e−10 or less. All closed cells have
  certified positive Jacobian and κ₂ ≤ 50. Counts are of free components;
  the C⁰ column only counts an otherwise identical stack (one value shared
  rather than two coefficients). No comparison of errors, time or memory
  to an unsolved space. No claim of superiority over immersed THB.

## Replay

Python with NumPy, SciPy, gmpy2, optional MKL LP64 (used for the archive;
configure `MKLROOT` as for the physical solver). Run from the repository:

```sh
cargo build --release --locked --offline --example physical-grid-cells
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=4 MKL_THREADING_LAYER=GNU
export MKL_INTERFACE_LAYER=LP64 SCT_THB_DIRECT=mkl
for cohort in primary reserve; do
  python scripts/experiments/recipe_hex/sweep_oracles.py build/replay "$cohort"
done
(cd docs/results/sweep-oracles && sha256sum -c SHA256SUMS)
```

Each JSON includes the exact recipe, determinant lower bound, squared
condition upper bound, thresholds by verdict and both sets of metrics.
The paired NPZ files contain the full coefficients, physical sites,
displacements and stress tensors. `SCT_THB_DIRECT=scipy` is the portable
solver. The analytical load callbacks are **not** new job syntax. The
ordinary v1 route covers the constant-traction subset; its selection and
refusal checks are separate from this study.
