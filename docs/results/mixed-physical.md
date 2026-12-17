# Do interior speeds and T junctions affect the immersed solve?

[Net protocol](mixed-physical-protocol.md) 8729aa83 ·
[Partial plan supplement](mixed-partial-protocol.md) 508cce42 ·
[Section rule](../capabilities/mixed-physical.md) 269ae79c ·
[Measurements](mixed-physical.json).

**The partition comparison passes. The separate ideal diamond volume
check fails.** Changing the parameterization or omitting the closure
did not change the physical solution beyond roundoff on these tests.
Integrating the fitted domain very accurately does not remove any error
between a sketch and its polynomial fit.

## What was held fixed

Rebuild the direct mixed sweep from the two histories. Apply the same
bottom clamp and constant vertical traction of −1 MPa on the horizontal
end. The displacement is the existing physical Q2 field. The initial
grid is 9 × 5 × 6 on both histories. The local run bisects the central
band once in three directions. Only the THB leaf rows receive integrals.
There is no residual marking, fitting of the material, or support set
copied from another solve during this comparison.

| Input | Partial pieces / partial joins | Closed elements in either net | Uniform energy (N mm) | Local energy (N mm) |
|---|---:|---:|---:|---:|
| Two cuts | 225 / 16 | 277 | 1.451482784410 | 1.889851552042 |
| Same cuts and round | 449 / 24 | 523 | 1.119175858686 | 1.489501854706 |
| First reserved rounded diamond | 38 / 20 | 50 | 0.340186052532 | 0.351299531753 |

For the first two rows there are 1,617 free displacement components
on 270 leaves, then 4,914 on 1,320 leaves. The reserved solve uses
3,630 then 11,532 free components. The same counts, active support
decisions and extension sparsity occur on each of the three routes.
The change between levels on the two cuts is large. None of these
grids is offered as a converged mechanical reference.

The rounded partial plan gives 166,928.724813052 mm³ and 3,066.944649 mm²
loaded area on either grid. The shortcut proves 70 full leaves, then
518. Disabling it changes the largest moment by at most 1.28e-15 leaf
volumes on this plan. No other leaf is adjusted to balance the total.

| Worst discrepancy, same grid | Two cuts | With round | Reserved round |
|---|---:|---:|---:|
| Relative strain energy | 1.18e-15 | 7.94e-16 | 9.80e-16 |
| Relative coefficient vector | 1.32e-14 | 1.32e-14 | 1.07e-14 |
| Relative tensor stress at common probes | 5.45e-15 | 6.28e-15 | 5.11e-15 |
| Interior probes | 277 | 521 | 48 |

Differences are rounded up and compare each alternative to the direct
net. Probe the midpoint of each direct swept interval and the centre
of the upper rectangle at mid-height for each rounded band. The values
are Euclidean norms over those probes, not a continuous error norm.
The worst projected residual was below 1.87e-14 and the force imbalance
below 4.03e-13. Both closed nets gave identical physical section data
on the rounded case. They reuse one round certificate. The partial plan
changes the section grouping and therefore tests different sums.

## Controls and failures

* Across 100 development and 20 reserved diamonds, both circle
  orientations and the two histories, the largest moment difference
  is below 2.69e-15 leaf volumes. The relative volume error against the
  original unsplit fitted integral is below 4.45e-16. Analytic unit tests
  cover all 125 powers on a box, a triangular tip and a circular collar.
  The box also reproduces uniaxial displacement and stress at zero Poisson
  ratio with and without local refinement.
* Ordinary q6 per element, with no physical panel subdivision, gives
  maximum zeroth-moment changes of 1.236 and 1.239 whole leaf volumes
  on the plain and rounded histories. On the plain one, total volume
  agrees to 7e-16. This deliberately coarse control demonstrates how
  binning can move material between leaves. It **does not** measure
  the composite q6 pilot in the production solver.
* Against the **ideal straight-sided** diamonds the 1e-10 volume check
  fails on 66/100 development and 14/20 reserved histories, worst
  5.16e-9 and 1.79e-9 respectively. The older graph fitter rounded inner
  handles even for oblique lines. The two circle fits differ from ideal
  circular cuts by 2.81e-7 or less. That distinct source approximation
  remains and lies within the original analytic volume envelope.
  No ideal-profile accuracy follows from the partition result.

## Replay

At revision 269ae79c, from the repository root, with the sources and
prerequisites in the linked capability, use the following order.

    export PYTHONPATH=scripts:scripts/experiments OPENBLAS_NUM_THREADS=1
    cargo build --release --locked --example mixed_moments
    python3 -m unittest discover -s tests -p test_mixed_sections.py
    python3 tests/references/mixed_moments.py --kernel target/release/examples/mixed_moments
    cargo test --release --locked --test mixed_sweep -- moments:: --include-ignored --nocapture --skip moments::reserved --test-threads=1
    cargo test --release --locked --test mixed_sweep -- moments::reserved --include-ignored --nocapture

The archive stores full scalars for the three mechanical cases. Other
rows contain the relative ideal volume error followed by uniform and
local triples of maximum relative fitted volume error, moment discrepancy
in leaf volumes and relative load-vector difference. Use the same binary,
job and grid for both routes. No matrix dumps or field files are needed.
