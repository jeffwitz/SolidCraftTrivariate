# Joint transition at swept spline tips

This offline experiment connects a local change of partition to the complete
body. The [four isolated volumes](local-tip-partition.md) have a rectangular
back face that crosses the previous curved cut at the base of the final band.
Inserting them verbatim would break that trace. Instead move both sides of
each partial interface together while keeping the lower trace fixed. This
changes the spatial partition, retaining the incidence graph and parent count.
The design history never receives a replacement body.

![Top traces before and after the joint transition](tip-transition.png)

Dark curves are the original cubic walls. Green curves are the internal
splits. Each row shows the same physical coordinates on both sides.

## Input and construction

Start from an audited clamped atlas with a corresponding certified cell
plan and a constant feature-based load. The detector finds monotone pairs
in the three cyclic sweep frames and both sweep directions. Each pair
has opposite monotone wall ordinates, a common tip and one aligned
receiving parent with two transverse spans. Require disjoint triples,
fully split cubic sweep spans, a linear or quadratic transverse direction,
no embedded landmarks and a planar exterior cap with a common feature.
Use linear axial maps or the supported two-span rational axial profile.
The job and the supplied plan must come from the same original study.

With u increasing toward the shared face on the source span and away from
it on the receiver, displace the sweep coordinate by

    signed_width * B(u) * v(1-v) * w

where B is u³ on the source and (1-u)³ on the receiver, v runs across
one matched span and w runs from the base to the cap. This expression
assumes weights constant in the two in-plane directions. Use the actual
homogeneous controls for the construction. Elevate a linear transverse
axis exactly. The cubic axial weights are proportional to 1 below the
midpoint and 1+t² above it in local parameter t. The axial coefficients
are those of w times that denominator. Use the receiver span width,
capped at four times the narrower source width so peak excursion cannot
exceed that width. The optional unbounded mode reproduces the failed
receiver-only trial.

The base, walls, fillet, transverse span ends and opposite sweep faces
are fixed by the factors. The top moves in its own plane with unchanged
external perimeter. Matching internal traces cancel. Under the original
valid shell and preserved orientation this leaves the same material by
boundary degree. The Rust audit checks structure, orientation, exact
interfaces and equality of certified cell domains and map classes against
the source, including the singular integration cases. A failed check blocks
output. No independent proof of arbitrary input shell validity is supplied.

## Reproduction

Use a fresh output directory and the Python dependencies of the existing
[offline mechanical trial](automatic-q2-continuity.md), plus SymPy and
Matplotlib. SOURCE holds feature.json, auto.json and job.json. The derived
feature.json contains only the body. It is not a replayable CAD feature.
The new auto.json carries cell data without old solution coefficients.

```sh
export PYTHONPATH=scripts:scripts/experiments:scripts/experiments/compact_pocket
export OPENBLAS_NUM_THREADS=1
cargo build --release --lib
rustc --edition 2021 scripts/experiments/tip_audit.rs -L dependency=target/release/deps \
  --extern solidcraft_trivariate=target/release/libsolidcraft_trivariate.rlib -o target/tip-audit
TIP_AUDIT=target/tip-audit python3 -m unittest discover -s tests -p test_tip_transition.py
python3 scripts/experiments/tip_transition.py "$SOURCE" "$OUT" target/tip-audit
python3 scripts/experiments/tip_plot.py "$SOURCE" "$OUT" tip.png
for q in 8 12; do
  n=mixed-balanced1.0-rail-smooth$q
  python3 scripts/experiments/affine_space.py "$OUT" "$q" --smooth --rails --mixed --balance 1
  python3 scripts/experiments/affine_check.py "$OUT" "$n"
  python3 scripts/experiments/trace_load_check.py "$OUT" "$n" 8
  python3 scripts/experiments/tip_compare.py "$SOURCE" "$OUT" "$n"
done
python3 scripts/experiments/tip_compare.py "$SOURCE" "$OUT" "$n" --order 12
python3 scripts/experiments/trace_lift_vtu.py "$OUT" "$n"
```

The comparison expects the same solve names in SOURCE. The seeded wedge
test varies scale, translation, direction, cyclic axis and receiver extent
over fifty instances. It checks analytic volume, orientation and source
immutability. Refusals cover landmarks, orientation and a nonplanar end.
See the [remaining mechanical failure](../blockers/2026-12-15-tip-transition.md).

## Automatic selection on a native atlas

Build target/tip-audit with the commands above. Supply a native body, a
feature containing a body, or a study directory from the matching solve.

```sh
export PYTHONPATH=scripts:scripts/experiments:scripts/experiments/compact_pocket
python3 scripts/experiments/auto_tip.py "$SOURCE" "$OUT"
TIP_AUDIT=target/tip-audit python3 -m unittest discover -s tests -p test_auto_tip.py
```

Use a new or empty destination. Read report.json first. When changed is
false, retain the original input. On success a file input produces body.json.
A directory produces the three derived study inputs above, without solving.
The study mode assumes the supplied auto.json already describes that source.
No desktop preference changes.

The detector enumerates declared partial receiver faces. Require exactly
two aligned full sources covering the two transverse spans of one swept
face. Use the extrusion direction and the transverse chord of the planar
cap to recover orthogonal axes. Their cross product supplies the sweep
direction. Dot products and the inverse frame use rational arithmetic
without unit-vector normalization. This permits oblique physical frames
while retaining the original parameter-axis convention. Check the original
monotone tip contract in that frame. Already curved splits are left alone.
Require a strict increase of squared sine between the two edge tangents
at both source wall endpoints in physical coordinates. This is only
an endpoint test. It gives no bound on local stress or full-cell quality.

Skip incompatible and overlapping groups. Check the full candidate atlas
in Rust. On a candidate refusal, bisect the batch and recheck additions
against the accumulated result. Invalid source and unexpected process
failures abort. The status certified concerns map admission and unchanged
integration classes only. No claim is made for other surfaces, arbitrary
orientations in parameter space or a generic CAD repair.

The additional 50 oblique wedge tests vary identifiers, chart order, scale,
translation, direction and width. They check Rust admission, immutable
inputs and second-pass stability. A separate controlled refusal checks
batch isolation. The two native pocket regressions produce no proposal.
The crossed study produces the same feature, plan and job bytes as the
bounded trial above. Its mechanical failure therefore still applies.
