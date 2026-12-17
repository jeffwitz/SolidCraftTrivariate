# Does separating material remove spurious load transfer?

[Frozen protocol bfc71866](mixed-separated-field-protocol.md) ·
[Implementation 902b858b](../capabilities/mixed-separated-field.md) ·
[Measurements](mixed-separated-field.json)

## Independent patch

Two unit-height bars of unit x width are separated by a slot from 0.45
to 0.55 in y. Both are clamped at z=0. Only the left bar carries unit
compressive pressure. With zero Poisson ratio the exact stress has just
one nonzero entry, σzz = −1 MPa on the left. The right bar is at rest.
The exact strain energy is 0.45/(2 × 1000) = 0.000225 N mm.

| Four intervals | Free vector DOFs | Energy (N mm) |
|---|---:|---:|
| Shared | 540 | 0.00020917371244 |
| Separate | 720 | 0.00022500000000 |

The shared result is 7.03% low. The separated uniform and local runs at
four and five intervals all passed. In the five-interval case both
branches can occupy the same leaf. The largest scaled coefficient
defect over the 50 transformed cases and ten held-out cases was
5.08e-12 or less. Relative energy errors stayed below 6.57e-14.
Stress and displacement checks on both sides passed. The two spaces
have different dimensions. This is a consistency check, not an
efficiency comparison.

## Two intersecting cuts

The same archived job and typed operations as the [support
audit](mixed-support-connectivity.md) were used. All degrees of freedom
below are free displacement components. Energies are in N mm.

| Body | Grid | Shared DOFs | Shared energy | Separate DOFs | Separate energy |
|---|---|---:|---:|---:|---:|
| Plain | Uniform | 1617 | 1.451483 | 1683 | 1.765667 |
| Plain | THB | 4914 | 1.889852 | 5073 | 1.960381 |
| Rounded | Uniform | 1617 | 1.119176 | 1683 | 1.383052 |
| Rounded | THB | 4914 | 1.489502 | 5073 | 1.548637 |

All four separated solves passed. The uniform split recomposed the
moments and loads within 8e-17 of a full leaf volume or face area.
The local grid needed no within-leaf split. Maximum relative residual
was below 1.26e-14 and imbalance below 4.18e-13. Displacements and
stress tensors were finite at 225 and 449 interior probes respectively.

There is a substantial change on the coarse grid. Component separation
also changes extension stencils and clamp pairing. The energy difference
does not isolate any one change or establish which stress peak is more
accurate. Neither a reference peak nor a convergence rate was measured.

## Reproduction

Use the [experiment dependencies](../capabilities/mixed-separated-field.md)
and rebuild the Rust example.

    export PYTHONPATH=scripts:scripts/experiments:tests
    export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
    cargo build --release --locked --example mixed_moments
    python3 -m unittest discover -s tests -p test_mixed_separated.py
    python3 tests/references/compare_mixed_separated.py --kernel target/release/examples/mixed_moments
