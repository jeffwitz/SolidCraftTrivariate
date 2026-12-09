# Claim results: compact and regular blind-pocket IGA witness

## Scope and conclusion

This report covers one frozen circular blind-pocket witness, not a general
qualification of the five-parent construction or of singular NURBS maps. The
analysis consumed complete `NurbsBody` JSON files emitted by Rust; Python did
not rebuild either geometry. The supplied archive
`comparaison_iga_poche_5_9.zip` was unavailable, so this is not a reproduction
of that archive's exact implementation.

The protocol-compliant affine patch test and the pressure/clamp experiment
passed for both Rust-generated bodies. For the compact cases whose original
manufactured-solution error integral was actually computed, the reference
procedure (`q20`, adaptive subdivision to depth 8) remains **indeterminate**
because the energy integral did not meet the frozen `1e-8` convergence gate.
Compact r6/q8 was interrupted during factorization before integration, and
r6/q12 was not run. This failed gate applies to the computed cases; its
thresholds and results were not changed. A separately frozen Duffy-reference
protocol then passed its q20/q24 gate for all 24 combinations
(two bodies, refinements 1/2/4/6, assembly q5/q8/q12), and the reported
energy-error norm decreased across all four refinements for each body and
assembly order. This additional result supports analysis admissibility only
for this witness and protocol.

The comparison does **not** qualify all blind pockets, a generated corpus, a
held-out set, or SolidCraft history/plugin integration. It does not show that
all compact singular maps are mechanically admissible.

## Frozen inputs and revisions

| Item | Value |
| --- | --- |
| Rust geometry source commit | `b664a4e0f8775c1962a72847dfa69ac63ad87b07` |
| Rust geometry source tree | `b2d1feeb27ac0b722e5c850a7d1e9c3640d5650e` |
| Analysis adapter / measurement-matrix tree | `c48d97d05662bfbdd0aa68bdd52416b6b3bdaed5` (M1/M2/M3 matrices ran on this tree) |
| Post-measurement reporting-only fix and serialization tests | `4bef66e81202e30ffaf57c8ee21dc32150a092be` |
| Primary frozen protocol | `c2225a2` |
| Duffy protocol amendment, frozen before Duffy results | `06e9ed7` |
| Rust source recipe SHA-256 (`tests/blind_pocket.rs`) | `2a7fcc6c587f9818408ed253057df416eadbed9532cf773d0d7bcb2205aa7829` |
| Canonical request SHA-256 | `8e320a639e9a0bcb5c87e00b4685bfb4f64472692bd200c26c9ecabf2f84e243` |
| Compact body, 5 parents, SHA-256 | `ea9c24a051cc2feb4011d46269d6d9bf7c7fca7fcfd89603d0199f3173fec020` |
| Regular body, 9 parents, SHA-256 | `e1936a0eb200d194df3f668331ef3afa17c92a6716557e5995ad01f3fdf70e76` |
| Witness | 6 × 8 × 5 mm prism; upper-entry circular pocket, center (3,4) mm, radius 2 mm, depth 2 mm |
| Material | E = 210000 MPa, ν = 0.3; Mandel shear scaling by √2 |
| Runtime | Python 3.12.3, NumPy 2.4.4, SciPy 1.17.1; 8 CPU cores visible; BLAS/OpenMP set to one thread per process |

The body files are in the external artifact directory
`/tmp/sct-compact-iga-witness-final2/`; the canonical request is in
`/tmp/sct-compact-iga-witness-final-20261209/request.json`. They are not
versioned in this branch. Their hashes above identify the exact tested bytes.

The named test writes `compact-body.json` and `regular-body.json` directly
from `blind_pocket_with_mode`; these are the two expected filenames. To
regenerate the witnesses from the recorded Rust source revision:

```bash
git switch --detach b664a4e0f8775c1962a72847dfa69ac63ad87b07
SCT_BLIND_POCKET_IGA_OUT=/tmp/repro cargo test --profile iter --locked --offline \
  --test blind_pocket write_owner_iga_comparison_bodies \
  -- --exact --ignored --nocapture
sha256sum /tmp/repro/compact-body.json /tmp/repro/regular-body.json
```

The M1/M2/M3 measurement matrix completed on adapter tree `c48d97d`, before
the reporting-only serialization fix in `4bef66e`. That fix changes only how
reference-dependent M2 norms are represented when the frozen q20 reference
has not converged: those fields become JSON `null`. It does not change the
solver, quadrature, reference estimates, numerical results, or acceptance
gates. The targeted serialization checks were run after the fix.

The independent reader preserved the Rust parent controls, weights, degrees
and knot vectors. It elevated the analysis geometry to degree two exactly and
used exact shared traces for C0 interface coupling. At refinement levels
1/2/4/6, scalar DOFs were:

| Parents | Level 1 | Level 2 | Level 4 | Level 6 |
| ---: | ---: | ---: | ---: | ---: |
| Compact | 123 | 352 | 1416 | 3648 |
| Regular | 171 | 496 | 2016 | 5216 |

All 8 compact and 16 regular interface traces passed exact homogeneous-map
checks after their stored orientation transforms and a common homogeneous
gauge. The compact central map has four declared transverse singular corner
edges; the regular nine-parent floor has no corresponding singular corners.
The sampled maps in the reported integrations had positive orientation. This
report does not replace the Rust geometric certificates or claim a new global
coverage proof.

## M1 — affine patch test

Command (wall time 2.90 s):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 /usr/bin/time -p python3 \
  tests/references/blind_pocket_iga_body.py \
  /tmp/sct-compact-iga-witness-final2/compact-body.json \
  /tmp/sct-compact-iga-witness-final2/regular-body.json \
  --refinements 1 --m1-order 12 --m1-refinement 1
```

| Measure | Compact, 5 parents | Regular, 9 parents | Gate |
| --- | ---: | ---: | ---: |
| Scalar DOFs | 123 | 171 | — |
| Maximum relative displacement reproduction error | 6.99e-16 | 8.73e-16 | ≤1e-8 |
| Maximum relative strain error | 5.15e-14 | 1.18e-14 | ≤1e-8 |
| Maximum relative stress error | 3.97e-14 | 1.19e-14 | ≤1e-8 |
| Relative weak residual | 3.75e-10 | 1.80e-10 | ≤1e-8 |
| Relative force imbalance | 1.15e-17 | 1.50e-17 | ≤1e-6 |
| Reported volume (mm³) | 214.8672586893 | 214.8672587765 | — |

All M1 gates pass. The reported numerical volume estimates differ by about
8.7e-8 mm³; this is a quadrature-level comparison, not an exact
cross-representation volume identity.

An earlier preliminary M1 run had a relative weak residual near 0.37 due to
an inverse-Jacobian axis-ordering error in the analysis adapter. It was
classified as an adapter failure, fixed in commit `1aa8aba`, and not counted
as a geometry failure. The table above is the protocol-compliant rerun.

## M2 — original fixed Gauss-20 reference

The frozen original method compares adaptive subcell estimates through depth
8 and requires both displacement and energy integral changes ≤1e-8. Regular
r1/r2 passed for all q5/q8/q12 combinations. Compact cases did not pass the
energy-reference gate:

| Compact refinement | q5 energy change | q8 energy change | q12 energy change | Status |
| ---: | ---: | ---: | ---: | --- |
| 1 | 5.187e-6 | 5.067e-6 | 5.020e-6 | Indeterminate at depth 8 |
| 2 | 1.212e-6 | 1.180e-6 | 1.170e-6 | Indeterminate at depth 8 |
| 4 | 1.577e-7 | 1.444e-7 | 1.407e-7 | Indeterminate at depth 8 |
| 6 | 5.744e-8 (indeterminate) | Interrupted before integration | Not run | Partial: q5 indeterminate; q8 interrupted; q12 not run |

For the compact integrals that completed, the displacement integral had zero
reported last-depth change, but that does not cure the failed energy-integral
gate. Compact r6/q8 was interrupted during the SuperLU factorization after
571.80 s for the partial command, before its error integral was evaluated;
r6/q12 and the remaining regular r4/r6 original-reference cases were not
run. The compact r1/r2/r4/r6-q5 error norms retained in the pre-fix raw
logs are diagnostic estimates only and are not qualified M2 results.

After the reporting correction below, a targeted rerun explicitly serialized
all reference-based error norms as JSON `null` for compact r1/q5 when the
reference remained unconverged. The exact original method and its `1e-8`
gate are unchanged. The raw pre-correction log is retained externally at
`/tmp/sct-compact-iga-witness-final2/m2-full.log` so the earlier diagnostic
values and interruption remain auditable.

## M2 — separately frozen Duffy q20/q24 reference

The dated Duffy amendment (`docs/results/2026-12-09-blind-pocket-iga-duffy-protocol.md`)
was committed before any Duffy measurement. It keeps the same bodies, field,
material, q5/q8/q12 assembly, refinements and acceptance gate. Singular
corner cells use the frozen two-triangle Duffy transform; regular cells use
tensor Gauss. q20 and q24 estimates must agree within 1e-8 for both squared
error integrals before any error norm is reported.

All 24 combinations passed q20/q24 convergence. The table shows q5/q8/q12
relative energy-error norms in that order; each sequence decreases from
refinement 1 to 2 to 4 to 6.

| Parents | Level | Scalar DOFs | q5 / q8 / q12 relative energy error | Max q20/q24 energy change | Max q20/q24 displacement change |
| ---: | ---: | ---: | --- | ---: | ---: |
| 5 | 1 | 123 | 4.59986e-2 / 4.59726e-2 / 4.59714e-2 | 2.75e-9 | 3.96e-13 |
| 5 | 2 | 352 | 3.26079e-2 / 3.26065e-2 / 3.26063e-2 | 8.98e-15 | 6.35e-16 |
| 5 | 4 | 1416 | 4.48706e-3 / 4.48697e-3 / 4.48696e-3 | 9.44e-15 | 2.91e-15 |
| 5 | 6 | 3648 | 1.73552e-3 / 1.73550e-3 / 1.73550e-3 | 1.18e-14 | 8.98e-15 |
| 9 | 1 | 171 | 4.37979e-2 / 4.37823e-2 / 4.37822e-2 | 2.99e-9 | 3.75e-13 |
| 9 | 2 | 496 | 3.12461e-2 / 3.12461e-2 / 3.12461e-2 | 9.45e-15 | 2.85e-16 |
| 9 | 4 | 2016 | 4.17121e-3 / 4.17121e-3 / 4.17121e-3 | 9.55e-15 | 4.45e-15 |
| 9 | 6 | 5216 | 1.63188e-3 / 1.63188e-3 / 1.63188e-3 | 1.14e-14 | 1.15e-14 |

Every M2 solve had finite outputs; free-system relative residuals were at most
1.46e-14, and relative force imbalances were at most 1.17e-14. The Duffy
integration gate passes for this witness. The q20/depth-8 method remains
indeterminate for each compact case whose error integral completed in the
partial original-method run; the interrupted and unrun cells are listed
separately above. The Duffy result is reported as a separate, pre-registered
method rather than a retroactive replacement.

### Duffy command and execution record

The r1/r2 matrix completed in 123.29 s. The r4/r6 command produced all 12
expected body/refinement/order result objects and ended with `/usr/bin/time`
reporting real 3710.47 s, user 3589.80 s and sys 14.13 s. The exec session
identifier disappeared before its process exit code could be recovered. The
raw log contains all 12 converged JSON records and the final timing lines,
with no Python traceback; **no exact process exit code is claimed**.

```bash
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /usr/bin/time -p python3 \
  tests/references/blind_pocket_iga_body.py \
  /tmp/sct-compact-iga-witness-final2/compact-body.json \
  /tmp/sct-compact-iga-witness-final2/regular-body.json \
  --refinements 1 2 --m2-duffy --orders 5 8 12

rtk proxy env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /usr/bin/time -p python3 \
  tests/references/blind_pocket_iga_body.py \
  /tmp/sct-compact-iga-witness-final2/compact-body.json \
  /tmp/sct-compact-iga-witness-final2/regular-body.json \
  --refinements 4 6 --m2-duffy --orders 5 8 12 \
  > /tmp/sct-compact-iga-witness-final2/m2-duffy-r4-r6.log 2>&1
```

Logs remain outside Git at:

- `/tmp/sct-compact-iga-witness-final2/m2-duffy-implementation-check.log`
- `/tmp/sct-compact-iga-witness-final2/m2-duffy-r1-r2.log`
- `/tmp/sct-compact-iga-witness-final2/m2-duffy-r4-r6.log`

## M3 — top pressure and fixed bottom

The complete 24-case matrix (two bodies × refinements 1/2/4/6 × q5/q8/q12)
completed in 608.95 s (real). The analytic top pressure resultant is
`48 - 4π` N. At the intermediate refinement 2:

| Body | Compliance q8 (N·mm) | Compliance q12 (N·mm) | Relative q8→q12 change | Gate |
| --- | ---: | ---: | ---: | ---: |
| Compact, 5 parents | 0.000755059780671705 | 0.000755053160110235 | 8.76834e-6 | ≤1e-5, pass |
| Regular, 9 parents | 0.000756278365785281 | 0.000756278365822457 | 4.91562e-11 | ≤1e-5, pass |

At refinement 6, q12:

| Body | Compliance (N·mm) |
| --- | ---: |
| Compact, 5 parents | 0.000760761099651831 |
| Regular, 9 parents | 0.000760832332921928 |

The relative compliance difference is `9.36255e-5`, below the frozen `1e-3`
gate. Across the 24 cases, maximum relative global force imbalance was about
`4.25e-15`; maximum free-system relative residual was `2.87e-14`. The
q12 pressure-resultant error was about `4.01e-11` at r1; q5 at r1 was less
accurate (`8.71e-5`) but remained a diagnostic integration result, not a
force-equilibrium failure.

Command (real 608.95 s):

```bash
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /usr/bin/time -p python3 \
  tests/references/blind_pocket_iga_body.py \
  /tmp/sct-compact-iga-witness-final2/compact-body.json \
  /tmp/sct-compact-iga-witness-final2/regular-body.json \
  --refinements 1 2 4 6 --m3 --orders 5 8 12 \
  > /tmp/sct-compact-iga-witness-final2/m3-full.log 2>&1
```

## Adapter/reporting corrections and targeted checks

Several early failures were adapter defects, not failures of the native
geometry: Jacobian inverse-axis order (`1aa8aba`), exact/float boundary
quadrature weight mixing (`8af4e6f`), a tiny interval introduced by mixed
float/Fraction clipping (`f00cd48`), and a vector reshape in the independent
error evaluator (`c67532d`). Their raw logs remain in the external artifact
directory. They were fixed before the final M1/M2/M3 results above.

The independent reviewer found that an unconverged original q20 reference
still exposed last-depth norms as if they were reportable. The analysis
adapter now serializes its four reference-dependent norms as `null` unless
the frozen reference-convergence gate passes. It does not change the solver,
reference estimates, or threshold. Two focused unit tests check false→null
and true→numeric serialization.

```bash
python3 tests/references/test_blind_pocket_iga_reporting.py
python3 -m py_compile tests/references/blind_pocket_iga_body.py \
  tests/references/test_blind_pocket_iga_reporting.py

env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /usr/bin/time -p python3 \
  tests/references/blind_pocket_iga_body.py \
  /tmp/sct-compact-iga-witness-final2/compact-body.json \
  /tmp/sct-compact-iga-witness-final2/regular-body.json \
  --refinements 1 --m2 --orders 5 \
  > /tmp/sct-compact-iga-witness-final2/m2-serialization-check-original.log 2>&1

rtk proxy env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /usr/bin/time -p python3 \
  tests/references/blind_pocket_iga_body.py \
  /tmp/sct-compact-iga-witness-final2/compact-body.json \
  /tmp/sct-compact-iga-witness-final2/regular-body.json \
  --refinements 1 --m2-duffy --orders 5 \
  > /tmp/sct-compact-iga-witness-final2/m2-serialization-check-duffy.log 2>&1
```

The unit check passed 2/2. The targeted original M2 command exited 0 in
11.09 s: compact r1/q5 has `reference_converged=false` and all four
reference-based norms are `null`; regular r1/q5 has a converged reference and
numeric norms. The targeted Duffy command exited 0 in 6.41 s and both bodies
have converged references and numeric norms. `py_compile` and `git diff
--check` passed.

## Unrun, interrupted and qualification limits

- The supplied external benchmark archive was unavailable.
- The compact q20/depth-8 cases whose error integrals completed did not
  satisfy their convergence gate; r6/q8 was interrupted before integration
  after 571.80 s, r6/q12 was not run, and the original-reference r4/r6
  regular matrix was not run.
- The long Duffy r4/r6 process yielded all 12 expected results and timing,
  but its exact exit code was lost when the command session disappeared.
- No generated or held-out geometry corpus was run. No claim is made for
  off-centre pockets, other radii/depths, other compact singular maps, or
  general mechanical admissibility.
- No SolidCraft GUI/plugin, history, Undo/Redo, host save/reopen, STEP, or
  connected-body qualification was performed by this IGA workstream.
- `make check-full` and repository-wide tests were not run.

The next scientific step is to retain this witness as an independent
reference case and preregister a generated/held-out geometry set before
making any broader compact-versus-regular mechanical claim.
