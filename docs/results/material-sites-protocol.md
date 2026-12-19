# Claim: material-site reproduction on the complete native crossing

Freeze at 9a15b021 before solving. Owner permits replacing internal parents.
First isolate whether inherited parameter directions are necessary in the
field. Keep native integration geometry and boundary ownership; repartition
in *physical* coordinates by overlapping supports, not an edited CAD body.
No background grid functions. This is a meshfree rational partition of unity
comparison, NOT fitted U-spline extraction. Same opening-bevel-fit job, archive,
P5, four profiles, thresholds, equilibrium, contact and order sensitivity
checks as [before](opening-bevel-fit-protocol.md). No independent new shape.
Freeze evaluation before opening archived fields. Hold back both A and B
until solves complete. No stress input to generation or assembly. Reuse XYZ
and new P5 raw tensors (stresses.npz SHA256
eacd156572c59e0be551caa54cb59668228a3c297a8b53a96ffdb6745264bcc5).

Material sites from native boundary and volume quadrature, seeded greedy
separation with transverse sizing at curvature maxima. Radius set from
geometry and local point coverage before solving. Reproduce degree two by
weighted moving least squares with compact positive polynomial weights.
Require finite positive pivots and check constant/linear precision and
derivatives at evaluation. Exact base clamp by multiplying the free field by
signed height. Uniform translations retained as prescribed lifting for resultant
reactions. Gauss orders 4 and 6 on metric panels, end load 16. Report per-side
traces at 4x4 interior points of every native contact, as consistency checks
of a single physical field. No THB leaves: verify zero support value and
first derivative at cutoff instead. No smoothing. Keep failed gates. No
assertion of visibility across narrow gaps, global rank, certified quadrature,
full peak or accuracy on the lip. No change of the production solver.

## Single additional resolution, before either profile comparison

Order four at the pilot spacing (mean box pitch, seed 4519) gave half-work
1.86721. Freeze one further resolution with 0.60 times that pitch in all
directions, retaining the physical widths and centers of the sizing field.
Same seed (non-nested), MLS polynomial degree two and weight (1-r²/9)^4
inside metric radius 3, end load 16, panels of nominal metric length 1.8,
orders 4 and 6. No change of gates. Report both regardless of scores. Stop
on rank failure. Primary refined order 6, require refined order sensitivity.
No claim of asymptotic convergence. Exposed reference energy in the old
report; no profiling against stations for site selection or order choice.

## Independent fitted arm: interior chord relaxation

New map family, not the physical-site space. Before its construction and
solve freeze one conservative repair on the complete native crossing:
scan regular parents, single cubic span along a direction, constant weights;
select if any end control interval is under 1/100 of its control-row chord.
Elevate transverse linear axes to quadratic. Replace only interior handles
by the exact one- and two-thirds points on their chord. Preserve **all six**
homogeneous faces up to scale and degree elevation. Reject changes with
unproven regularity. Audit full body and preserve all design lineage; keep
unchanged parents including singular charts. No selecting by stress, ID or
position. Report condition numbers at the previously worst Q2 and rational
face samples (same surface parameters) as diagnostics, not shape-wide bounds.
Rerun the native matched rational field, minimum two, smooth and rails,
orders 6 and 8 with the unchanged opening-bevel-fit gates. Reuse identical
conforming parent box intervals only after checking their identity. Record
a refusal if inadmissible. No reclassification of the site method as fitted.
