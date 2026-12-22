# Capability: projective conditioning of ruled STEP carriers

The STEP writer emits independent 3D edge curves and surface carriers, not
p-curves tied to their parameter coordinates. This rule is specific to
that representation. It changes no material, geometry stored in the model,
lineage, orientation, topological order, knot vector, regularity certificate,
analysis status or tolerance. All existing weight and domain checks precede
the rule. It is not a way to repair a folded or unaudited input.

## Domain and identity

For an unjoined, positive two-pole segment, or a positive Bézier surface
with a degree-one direction and no explicit knot vectors, compare the
minimum weight on each end rail with the maximum on the other. The
endpoint *speed* ratio of a rational line with weight ratio `r` is `r²`.
If the smaller possible ratio exceeds `2^26`, its square exceeds the
reciprocal of binary64 epsilon. This is a dimensionless encoding choice,
not a length tolerance. Use the first qualifying linear axis. If neither
axis qualifies, keep the previous common maximum. Exclude surfaces with
explicit knots. Joined curves retain their existing handling. Never
replace a higher-degree edge with a line by this rule.

Divide each entire homogeneous rail `A` and `B` by its respective maximum
weight `a` and `b`. For a two-pole segment the new weights are both one.
The original Bézier map at `t = a s / (b (1-s) + a s)` is the new map at
`s`: clearing the positive denominator gives

```
(b (1-s) + a s) ((1-t) A + t B) = a b ((1-s) A/a + s B/b).
```

This change is strictly increasing with fixed endpoints. It preserves the
entire ruled surface and all transverse trace loci. Euclidean pole and
knot conversions to STEP still have their usual finite precision. The
identity is exact *before* that conversion. It is not a guarantee of any
particular reader's accuracy or an analysis certificate.

## Regression and reproduction

`cargo test --profile iter --offline --locked --lib step_boundary::ruled`
checks 50 generated rational surfaces with transformed copies, both axes,
both weight orders and a cleared homogeneous identity at a determining
set for bidegree (1,2). Mixed rails, equality at the binary64 threshold,
higher-degree curves and explicit knots retain their previous gauges.

Run `cargo test --profile iter --offline --locked --test regular_sections
smooth_section::disk_step_from_the_original_block_route` with `STATION_OCCT`
pointing at the compiled `tests/references/compiled_sweep_step.cpp` reader
and `STATION_OUT` a private directory. The nonuniform disk built by the
original block route on `e796ab1c` failed reader validity. Rebalancing
surfaces alone left two transformed disks failing mass integration. The
regression exercises four placements and knot clocks with both parts of
the change; it checks weights even when the external reader is absent.
The native station route is not used as a fallback or reference builder.
