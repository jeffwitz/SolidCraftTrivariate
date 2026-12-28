# Claim · Smooth cubic fields on loaded concave rails

[Protocol frozen at 11a41fa8b](cubic-protocol.md). The four level-12
comparisons and their level-16 refinement checks pass the numeric gates.
Three of the four coarse runs fail. [All 18 rows](cubic.csv) include
the archived quadratic controls and the matched cubic C0 control.

**Recommendation.** Carry a degree-independent extraction interface into
Rust with smooth cubics as the first target for loaded fillets. Pause
specializing that extension for C0 quadratics. Retain the current Rust
vertical solver and the Q2 regression fields. No product admission or
change to CAD, STEP, supports or design partition.

## Comparison

The independent references are the prior plane strain, Fourier and
axisymmetric T6 solves. The two finest FEM levels pass stability on the
augmented common probes. The Q2 rows use the improved [strip grading](spacing.md).
The table gives maximum raw component errors as percentages of the
largest absolute reference component. Each row represents a load, with
two loads on the same step. The three cubic levels use C2 inside each
original smooth span and shared C0 traces across spans.

| Load | Q2 free | Q2 error | Cubic 8 | Cubic 12 free | Cubic 12 | Cubic 16 |
|---|---:|---:|---:|---:|---:|---:|
| Oblique step | 108950 | 3.143 | **7.038 fail** | 18800 | 1.006 | 0.799 |
| Varying pressure | 108950 | 2.963 | **6.487 fail** | 18800 | 0.965 | 0.801 |
| Pocket floor | 111190 | 2.974 | **6.173 fail** | 19680 | 1.008 | 0.783 |
| Annular boss, axial | 104592 | 2.669 | 4.058 | 18048 | 0.806 | 0.735 |

At 12 the maximum energy error is 0.040% and vector displacement error
0.139%. Both global errors are slightly larger than Q2 for every load.
Peak errors across the tensor, von Mises and signed tangent are below
0.09%. Pointwise von Mises and signed tangent errors remain below 0.76%.
On the varying load the 6 to 9 quadrature check changes the tensor maximum
by less than 0.000001 percentage point. The worst point is on the shared
wall. Keep the two traces and both contact equations.

The separate derivative diagnostic on 52 rail stations per load, including
repeated endpoints, gives a difference below 2e-8% of the tensor peak
between the two strip limits. Across the adjoining volumes the jump is
up to 0.586%. The largest one-sided discrepancy against FEM on contact
is 0.364%. No band was removed.

## Cost and interpretation

| Load | Q2 stored entries | Cubic 12 entries | Q2 seconds | Cubic 12 seconds |
|---|---:|---:|---:|---:|
| Step | 17797283 | 10323724 | 37.5 | 18.3 |
| Varying | 17797283 | 10323724 | 37.7 | 18.5 |
| Pocket | 18187538 | 10782922 | 39.6 | 19.0 |
| Boss | 19490628 | 11388174 | 22.3 | 20.3 |

These are reduced sparse matrices before factorization. Recorded Python
wall times include construction, assembly, factorization and condition
estimation. Solves overlapped, each with one BLAS thread. Timings are
indicative only. The Q2 reassembly reproduced the archived displacement
vectors. Scaled condition estimates fell from 1.01–1.46 million to
0.28–0.37 million. Counts decrease by 5.65–5.80 times for unknowns and
1.69–1.72 times for stored entries. These ratios compare entire recipes.

Only the varying-load level-8 pair holds degree, geometry, cells and
quadrature fixed. At C0 the result is 70966 unknowns, 22899921 entries,
2.142% error. C2 gives 10200 unknowns, 5086871 entries, **6.487%**.
The latter fails. Increasing C2 to level 12 beats this C0 result on both
cost measures and local error. No universal factor at equal accuracy
can be inferred. The reviewer's single-span prototype reproduced 8567
unknowns and 0.94% against its own reference. That prototype omits the
oblique interface and uses a different background grid and sample set.

## Method and scope

Elevate each original homogeneous span to degree three. Insert simple
knots (triple for the matched C0 run), extract to Bernstein form and
apply the rational weight transformation to the field. Share the
boundary coefficients through the original grid topology and check
positions and proportional weights. Smoothness is confined to new knots.
Both contact rows act on each longitudinal spline coefficient. The
first three coefficients of a cubic numerator from the corner map to
quadratic coefficients by matching value and two derivatives. Apply the
same transformation to the denominator before reusing the quotient rows.
Check affine reproduction, support, periodic sector rotation, force and
moment balance. For the boss the full-turn sum cancels in-plane resultant
components by rotational symmetry. Only the axial components give an
independent full-turn balance check.

The extraction check compares with SciPy basis evaluation and compares
homogeneous geometry on 64 points per cell with the old restricted Q2
map. Maximum absolute difference normalized by the cell control scale
is below 1.5e-15. This floating-point regression supplements the existing
CAD checks. The scripts use the test topology and matching traces.
Arbitrary nonmatching interfaces, a side-loaded boss, ending fillets,
many-block lab parts and independent 3D tetrahedral comparisons remain
unqualified. No normal-block atlas is introduced.

## Replay

Run in a disposable copy of the bundled directory with Python 3.12,
NumPy 2.4.4, SciPy 1.17.1 and CVXOPT 1.3.3 with CHOLMOD. Keep assertions
enabled. The bundle includes the data for a direct audit and a full
field replay. The audit command alone checks the stored rows.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 cubic_compare.py audit
python3 cubic_check.py
python3 cubic_control.py
python3 cubic_compare.py solve
python3 cubic_compare.py probe
python3 cubic_compare.py audit
python3 limits.py step-p3-12-6-c2 vary-p3-12-6-c2 pocket-p3-12-6-c2 boss-p3-12-6-c2
```

For a repository-only copy supply the archived inputs as in spacing.md
and restore the four Q2 strip solution pairs before replay. The review
archive is not required for this comparison.
