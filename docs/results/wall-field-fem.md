# Stress jumps pass, but local correction of the constrained field fails

[Protocol](wall-field-fem-protocol.md) `84a4b4ea` · [fitted comparison](wall-field-fem/metrics.json)
`5bcba1d8` · [projected reactions](wall-field-fem/reaction.json) ·
[separate control](wall-field-fem/control.json) frozen at `371dae4a`.

**Do not use the wall lift plus tip corrections as a validated displacement
space.** On this one rounded two-cut history its gradients agree across
volumes but the displacement space is too stiff. Refining only at the two
tips fails to recover the energy and misidentifies the winning tip on B.
The archived global immersed THB control passes the two primary profile
checks and the additional leaf jump check. This is not a new solve of that
control on the end fan, nor an equal-size comparison.

![Stress at both tips](wall-field-fem/profiles.png)

Dots mark the largest sampled stress of each complete profile; crosses
mark the global THB winners. The plots zoom in on the ends of the same
0.5 mm inward profile, not the mathematical surface stress.

## Fixed reference and results

Same job as [matched five](mixed-matched-five.md): full Z=0 clamp,
−1 MPa on the horizontal end only, 70,000 MPa and ν=0.33. No load on
the round. Reused the independent P5 enriched tetrahedral solution and
its checked, re-evaluated tensor, not a fresh FEM solve. All 8,896 fixed
stations inverted into the fitted material with residual below 1e-8 mm.
A (Y=−19.4705) and B (Y=−14) are known planes. B was scored with frozen
code, not an unseen design. Different fits to the same sketch are not
identical domains. The fitted q13 volume and area are 166928.423 mm³ and
3066.939 mm²; FEM gives 166928.958 and 3066.957.

| Field | Free displacement components | Energy N mm | Error vs P5 | A / B von Mises L² at 0.5 mm | A / B peak movement mm |
|---|---:|---:|---:|---:|---:|
| FEM P5 | 995340 | 1.894341 | — | — | — |
| Fitted cubic, original working extraction | 15141 | 1.798850 | −5.04% | 25.31 / 25.94% | 2.23 / 41.69 |
| Same net + physical gradient lift | 11919 | 1.369028 | −27.73% | 56.28 / 57.14% | 1.10 / 40.95 |
| Lift + supported Q2, 2 mm | 12495 | 1.408378 | −25.65% | 47.40 / 48.33% | 0.50 / 0.93 |
| + THB 1 mm | 13608 | 1.410548 | −25.54% | 48.24 / 49.05% | 0.50 / 41.50 |
| + THB 0.5 mm | 14658 | 1.410865 | −25.52% | 48.66 / 49.54% | 0.45 / 41.50 |
| + THB 0.25 mm | 15651 | 1.410896 | −25.52% | 48.60 / 49.47% | 0.41 / 41.53 |
| Global immersed Q2 THB, archived mixed16 | 65970 | 1.882851 | −0.61% | 0.496 / 0.585% | 0 / 0 |

P5 selects the right tip on A (6.593 MPa) and the left on B (6.472 MPa).
The finest local correction selects the right on both (3.937 and 3.480 MPa),
missing amplitude by 40.29% and 46.23%. Tensor Frobenius errors are 56.11%
and 55.00%. At 1 mm the von Mises errors are 48.49% and 48.77%, also failed.
The global control gives 6.564 and 6.440 MPa at 0.5 mm. The 1 mm A peak
still moves 2.893 mm relative to FEM and **its FEM location was unresolved**.
No claim on that location, a global solid maximum, or a limiting corner value.

## Interfaces

Use the Frobenius norm of the full stress difference and Euclidean norm
of its product with the same unit normal. No stress recovery. The 4×4
interior Gauss points on each of 1,145 working contacts are evaluated in
the two different parameter frames, including opposite prism orientations.
Maximum physical point mismatch 2.14e-14 mm or less. The 74 C0 contacts
reaching cut walls and the 42 flagged reentrant contacts are covered;
these labels are not stress indicators. Maxima over the entire fitted set
also occur in both wall and reentrant subsets.

| Field | Max tensor jump MPa | Max normal traction jump MPa |
|---|---:|---:|
| Raw | 175.589 | 142.379 |
| Lift | 5.84e-7 | 4.13e-7 |
| Lift + finest local THB | 5.94e-7 | 4.20e-7 |
| Archived global THB, different contact set | 9.10e-11 or less | 6.31e-11 or less |

For the archive we independently evaluate each adjacent leaf's coefficients
at common points of every background face fragment, **not** by evaluating
the same global sampler twice. The 80,073 fragments include 8,788 coarse/fine
transitions and the empty extension. These are not 80,073 physical volume
joints. Within a leaf a single polynomial spans a geometric divider. The
fitted and immersed tests are checks for jumps, not equilibrium inside a
element or at the exact singularity. Both constrained routes meet the
1e-5 MPa jump target. Only the global control also meets the profile targets.

## Numerical scope

* Assemble the rational cubic on the actual 566-element wide fan, including
  four triangular prisms. Gauss tensor rules 9 and 13, collapsed triangle
  weights, load order 16. Use the signed physical lift before elimination of
  the independent clamp equations. The sum of unprojected entries on base
  rows alone is **not** a reaction for this lift. Check virtual translations
  and separately sum the projected residual on the pre-clamp variables that
  actually enter the boundary trace. All checked imbalances and residuals
  below 1e-8. Diagonally scaled SuperLU, two refinement steps.
* Add compact transverse Q2 corrections in ±6 mm squares around the two
  repeated prism apex projections. Four open quadratic spans along the full
  Y depth; this can tie separated material portions. Truncate in nested
  ±4, ±2, ±1 mm squares. No FEM peak in the marker. Screen normalized
  integrated basis mass below 0.001. Split cross and correction integrals at
  physical transverse knots, with 3/4 transverse and 9/13 depth orders.
  Include all coupling terms. Both terminal quadratures kept identical
  correction sets. Relative changes are 0.00746% in energy and ≤0.600%
  in von Mises profile norm. This is a sensitivity test, not a quadrature
  proof. Different blocks use different rules; the fitted background and
  longitudinal resolution are not refined. These levels do not establish
  an asymptotic convergence rate.
* The defect is present **before** local correction and worsens on imposing
  all gradient constraints. The near-plateau in energy is a reason to test
  broader background refinement, not evidence that every possible fitted
  C¹ method fails. Next compare a whole-domain refined background with the
  same wall treatment under a degree budget. Preserve sharp physical edges.

## Replay

Use the local archives of [wall first](wall-first-field.md), `peak-check`
and `matched-five/tensor.npz` under `~/solidcraft-artifacts` (the latter
under `mixed-sweep`). Checksums enforced in the readers. The following
writes numeric artifacts in `~/solidcraft-artifacts/mixed-sweep/wall-fem`.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    mkdir -p ~/solidcraft-artifacts/mixed-sweep/wall-fem
    cd scripts/experiments/wall_fem
    /usr/bin/python3 -B test_model.py
    /usr/bin/python3 -Bu base.py 9 13
    /usr/bin/python3 -Bu integrate.py 3
    /usr/bin/python3 -Bu integrate.py 4
    /usr/bin/python3 -Bu enrich.py
    /usr/bin/python3 -Bu compare.py
    /usr/bin/python3 -Bu validate.py
    /usr/bin/python3 -Bu control.py
    /usr/bin/python3 -B plot.py

No production, recipe, geometry or solver-default change.
