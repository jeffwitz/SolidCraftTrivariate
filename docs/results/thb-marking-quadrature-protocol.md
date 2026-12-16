# Claim protocol · does volume quadrature change the THB decision?

Base 961d5b57. Separate question from the [failed moment gate](knot-split-quadrature.md).
Freeze before evaluating any decision differences. No production changes.
The hypothesis is that the current order-six pilot captures substantially
the same residual mass per mark as denser controls at fixed displacement.
A finite test of sensitivity cannot certify an error bound or convergence.

## Frozen cases

* Diagnostic case. Use the crossed [inputs](crossed-localization/inputs.zip)
  and the first three marking states of [adaptive-grid](adaptive-grid.md)
  (42,849, 51,720 and 58,797 free vector components). Default frame,
  depth limit 5, budget 90,000. Reuse the archived order-six displacements
  or regenerate them by following the order-six path starting from the same
  geometry seed. Check masks, counts and energies against the published
  history before interpreting them.
* Hold-out. After the diagnostic case, use the new native L with circular
  and oblique square holes and a 0.7 mm upper round on the circular hole.
  [Generator](../../scripts/experiments/marking_quadrature/heldout.rs).
  Count 13, depth limit 4, budget 90,000. Use the first two marking states
  from the unmodified order-six path. Same crossed job except traction
  (0.35, -0.2, -1) MPa. Only CAD construction and certification were checked
  before freezing. No retuning or substitution if refused.
* Use the original solver's Q2 physical C¹ space, threshold 0.001, order-16
  loading, original skin stations and bulk fraction 0.5. Never move a probe
  or select a cell using reference stress information.

SHA256, in order (crossed feature and job, archived pilots 0–2,
held-out feature and sorted JSON job with trailing newline):

```
64a38bb01fa67c2da6517b81360361959d0a5316b2637506dc2607e2a2af6e81
e9de39e88acfbf60987008463b3a9d47f82814e4629ec7d3d9c24bf985954f3f
92b67557b5279bbcb567ebc34b8fb86e896074acff0bac37428cf5fe9ee2d3b5
75438a77e4c74ddaac09050049c5fd5998d76a609e6106e06471593c1188cec3
4a385911805324174d34aeebb93b232a27cc1fce125a7d6aac09285c38f0087a
22d6ccbbd0a274243e2af6a04a6ec44f1ba68c7aa9f85d381b96af6e2a5c091e
528da62dbdcffef6ae6a306111ceae8dabe3e0472690e21aada043b98eac9f6e
```

## Controls and decision

For each state hold coefficients, geometry, hierarchy, loads and boundary
residual fixed. Re-integrate the squared volume residual and support masses.
Compare q6 and secondary q10 with both R (current q12) and S (independent
NumPy/SciPy integration using nodal interpolation of rational geometry,
two Gauss-5 subpanels per panel per axis, cuts at 0.43, 0.57 and 0.43).
Share certified charts and production panel endpoints, but independently
compute the map, Jacobian, leaf assignment and reduction in S. Check S
against analytic moments on an affine box and a nonlinear map before use.
The controls are numerical comparators. Both still bin samples. Do not
use the defective general split or claim exact per-leaf moments.

Let e be the per-leaf **squared** equilibrium contribution, volume plus
natural traction. For marks M selected by a trial, report the fraction
of a control's total e in M. At the same mark count, measure regret as
the fraction in the control's best |M| leaves minus that in M. Use actual
bulk sets (including the last leaf), both directions. Report symmetric
difference, post-expansion changes including closure, normalized L1
difference of e, strong-set changes and free component counts. Record
even small threshold flips. Decisions must be compared before and after
expansion. Do not equate small set overlap with high regret.

* Require R and S in both directions to have regret ≤ 0.01 and each
  capture ≥ 0.48. Otherwise the state is inconclusive.
* For every state, require q6 against **each** control in both directions
  to have regret ≤ 0.02 and capture ≥ 0.47. These are fractions of total
  indicator mass. A 0.03 shortfall from half is the largest accepted.
  A failed state rejects the decision hypothesis. Apply the same gates to
  q10 separately. Missing states are inconclusive. Keep failures.
* Independently flag changes exceeding 0.5% of the control's free count
  in strong-set symmetric difference (count each vector three times)
  or 10% in newly refined parent count. Any flag requires follow-up,
  even with stable bulk mass. Compare R and S for these flags too.
* On the last tested state of each case, solve q6, q10 and q16 with the
  same q6 extension and loads. Record free components, time, energy,
  displacement and physical tensor stress differences relative to q16
  (area-weighted relative L2 over the common natural skin). Compare q6
  and q10 to a 2% stress sensitivity limit independently. This is a fixed
  cost-in-DOFs test, not comparison with exact stresses or a peak test.
  Time each quadrature and solve, including assembly. No speed claim.
* If q6 passes all checks without flags, stop here. Otherwise isolate the
  affected decisions and assess q10 before considering further integration
  research. Preserve disagreements. No automatic change to default order.
