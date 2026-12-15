# Selective continuity on the tutorial pocket

[Protocol](../pocket-auto-protocol.md) · [Results](continuity.json) · [Baseline and independent FEM](README.md) · [Contract](../../capabilities/automatic-q2-continuity.md)

The initial nodal elimination reached the conjugate-gradient iteration
limit at h1. No h2 run was attempted with that basis. Replacing the
elimination coordinates by Bernstein coefficients and prioritizing shared
endpoints kept the same equations, integration, solver limit and thresholds.
The following runs use this second implementation.

| Level | C¹ faces / total | Independent scalar coefficients | Free vector coefficients C⁰ → auto | Energy N·mm | Parent jump MPa C⁰ → auto | Probe MPa auto |
|---|---:|---:|---:|---:|---:|---:|
| h0 | 4 / 24 | 147 | 438 → 366 | 0.00282881 | 0.2381 → 0.2572 | 0.7513–1.0899 |
| h1 | 172 / 252 | 448 | 2988 → 1188 | 0.00286320 | 0.0907 → 0.1437 | 0.7846–0.7941 |
| h2 | 1936 / 2256 | 1896 | 21912 → 5280 | 0.00287739 | 0.0591 → 0.0693 | 0.8210–0.8367 |

The energy never exceeds the unconstrained value. Every free residual
is below 1e-12 and every sampled displacement jump below 5e-20 mm.
The maximum face RMS traction jump on promoted faces is below 2.5e-12 MPa.
No interparent face passes this test on this part. The parent jump rises
at all levels. The P2 FEM comparison uses 56,706 free displacement DOFs
on the full solid. The h2 energy is 0.235% below fine FEM versus 0.157% for
C⁰. The fine FEM probe is 0.8224 MPa, outside the h1 automatic interval.
The independent affine controls exercise genuine interparent coupling.
These observations do not establish equal accuracy or a speedup.

After the baseline commands in README.md, run from the repository root
with no pre-existing selective output directories.

```sh
PYTHONPATH=scripts python3 scripts/experiments/tutorial_pocket_continuity.py build/pocket-review
cargo test --locked --lib mechanical_job::polynomial
```

## Matched sections

After the [independent FEM replay](README.md#recreate-the-side-by-side-tutorial-section)
and the selective runs above, reproduce the six panels with

```sh
PYTHONPATH=scripts OPENBLAS_NUM_THREADS=1 build/fem-env/bin/python scripts/experiments/tutorial_pocket_maps.py build/pocket-review docs/rtd/tutorials/pocket-continuity-maps.png
```

All three differences use the same 134,992 physical samples.
The largest sampled absolute mismatch against FEM rises from 0.49616 to
0.80781 MPa. See step 31 of the [tutorial](../../rtd/tutorials/pocket-study.rst).
