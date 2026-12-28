# Claim · Smooth cubic fields on partial column interfaces

The [frozen protocol](protocol.md) at bfaaad55e tests two public native
bodies, with the second held back. The global primary result is
**indeterminate on the stacked bosses** and within limits on the cut
boss. The [additional stability check](stability.md) at 58ec2e0b2 passes
both. Keep the two verdicts separate. This supports a Rust implementation
of the [trace method](method.md) for vertical columns. It does not qualify
stress accuracy, fillets with partial walls or a production meshing rule.

## Where the savings survive

| Body | Field | Unknowns | Stored entries | Factor s | Peak MiB | Work N mm |
|---|---|---:|---:|---:|---:|---:|
| Stacked bosses | Q2 4 mm | 71745 | 12860001 | 12.25 | 1282 | 789.1023 |
| | Cubic 6 mm | 17055 | 7704985 | 1.26 | 608 | 789.0507 |
| | Cubic 4 mm | 31530 | 16777494 | 4.09 | 1031 | 791.4410 |
| Cut boss | Q2 4 mm | 42207 | 7385553 | 3.72 | 719 | 508.1379 |
| | Cubic 6 mm | 13788 | 5949623 | 0.91 | 455 | 508.8664 |
| | Cubic 4 mm | 23586 | 11957973 | 2.58 | 775 | 509.2211 |

Python processes ran sequentially on one machine with one BLAS thread.
Each time covers CHOLMOD symbolic and numeric factorization only. Both
use component-interleaved input and the same ordering policy. RSS covers
the whole process. Each number is one observation. At equal 4 mm size
the cubic matrix has more entries on both bodies. The 6 mm comparisons
change the cell count and the space together.

Both Q2 results reproduce the standalone Rust counts and work within
3e-12 relative. The load is a smooth downward body force with a distributed
elastic foundation, exactly the [offline regression](../../capabilities/column-elasticity.md).
No face load or clamp. The native body and STEP were regenerated from
each history by the checked Rust builder. FEM used the exported STEP,
so this experiment does not independently check the CAD history.

The first body has 28 parents and 40 partial interfaces out of 66, the
second 14 and 20 out of 32. Respectively 16 and 15 are partial in both
the planar and height directions. The cubic field covers 34 and 23 native
planar spans. Its 72 and 47 shared pieces include 16 and 9 denominator
changes. These are counts after native subdivision, distinct from CAD
interface counts. The coarser cubic grids have 36 and 13 one-cell planar
directions. Maximum sampled coefficient difference across the four runs
is below 1.5e-15, affine and axial errors below 1.3e-13, non-affine
displacement and stress errors below 9e-15. Rigid motions and uniform
strain follow from the partition and coordinate derivative checks.
The height factor is shared. No weak tie or added design parent.

## Independent load check

All values below are percentages against 2 mm ten-node tetrahedra on
the STEP. Displacement and stress use relative Euclidean norms over
the same 200 interior stations per body and all components. They do
not represent peak errors. [All comparisons](measurements.csv) include
the earlier 5 to 2.5 mm reference and both cubic levels.

| Body | Field | Work | Displacement | Stress |
|---|---|---:|---:|---:|
| Stacked bosses | FEM 2.5 mm | 0.136 | 0.139 | 3.45 |
| | Q2 4 mm | 0.151 | 0.153 | 3.76 |
| | Cubic 6 mm | 0.158 | 0.160 | 3.92 |
| | Cubic 4 mm | 0.145 | 0.146 | 3.13 |
| Cut boss | FEM 2.5 mm | 0.070 | 0.067 | 6.77 |
| | Q2 4 mm | 0.132 | 0.129 | 11.94 |
| | Cubic 6 mm | 0.011 | 0.018 | 13.68 |
| | Cubic 4 mm | 0.081 | 0.079 | 13.05 |

Between 5 and 2.5 mm the stacked-boss FEM work and displacement changed
by 1.006% and 1.013%. Both exceed the 0.5% requirement. The cut boss
changes are 0.422% and 0.393%. Both references are stable for these two
quantities between 2.5 and 2 mm. No stress threshold was set or passed.

**Exploratory diagnostic after the verdict.** Rank the 200 probes by
the Frobenius norm of the change in stress between the two cubics. The
largest discrepancies against 2 mm FEM rank second and fourth. On the
cut boss, probe 134 at (64.685, 32.351, 6.060) mm near the step edge
accounts for 90.87% of the squared discrepancy. The two cubics differ
there by 4.43 MPa against 88.66 MPa between the 6 mm cubic and FEM.
The two finest FEM fields also differ there by 31.65 MPa. Keep the
point. [All ranks](stress-diagnostic.csv) are diagnostics. A small
change between grids alone cannot bound the error.

## Reproduction and limits

The reviewer supplied column_field.py and fem.py in CdC_calcul_pour_Astra.zip.
Use these external research modules unchanged via PYTHONPATH. The replay
checks both hashes. Their rational incidence code, Q2 model, load and
tet10 oracle are independent of the new cubic basis. Incidence is shared
between the two column solvers. No external source is imported into Rust.

Run in this directory with Python 3.12, NumPy 2.4.4, SciPy 1.17.1,
CVXOPT 1.3.3 with CHOLMOD and Gmsh 5.0.0. Keep assertions enabled.
The bundle includes stored arrays for an audit with NumPy alone.
From a checkout, supply the path to the built wide_columns example.
The bundle accepts the same command without the builder argument.

```sh
python3 audit.py
bash replay.sh ../../../target/iter/examples/wide_columns
```

The supplied counting script reproduced the three public medians at 8,
4 and 2 mm on the 32 nativeframes/public-results bodies. Its count uses
one planar grid per parent and numerical point clustering. It is an
estimate. No private bodies were supplied and the private ratios cannot
be verified here. Keep the Rust field opt-in and retain Q2. Next test
the Rust implementation against these controls, then refine by local
stress information and check more loads. The separate loaded-rail study
does not establish compatibility of both extensions on one body.
