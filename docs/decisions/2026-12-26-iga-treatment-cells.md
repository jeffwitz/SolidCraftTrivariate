# 26 December 2026 · Local IGA volumes around treated edges

Kind · Capability. Owner decision. Clarifies [U0](2026-12-20-single-compiled-volume.md),
[U0-E](2026-12-21-deform-before-repartition.md) and
[D8](2026-12-05-planner-treatment-supports.md) for edge treatments.

## Authority

Additional volumes around a treated edge belong exclusively to the IGA
meshing recipe. Adding, refining, replacing or discarding a mesh must
leave the compiled native design revision byte-identical. An analysis
cell never becomes a logical design parent, design face, host selection,
CAD history operation or exported STEP seam. Changing mesh size, field,
quadrature, load or material cannot select a different CAD partition.

The design recipe owns the fillet, its radius and its physical faces.
The generic trivariate must already represent the treated material before
meshing. When constructing that design revision the kernel may insert
knots and move automatic guides or controls inside the existing parents
to accommodate the requested shape. Preserve parent identities, protected
supports and design lineage. Recertify interfaces, coverage and regularity.
A knot span is distinct from a new logical volume. This decision grants
no additional design parents for edge treatment.

If an oblique interface obstructs exact construction, first consider moving
an unprotected internal guide during design compilation. A protected guide,
insufficient clearance or missing proof can prevent that treatment. Refuse
it atomically and retain the prior valid revision. A solver band cannot add
the missing fillet, replace the native geometry or silently approximate it.
Conversely, an unsupported analysis must leave a valid CAD revision usable.

For the first smooth-contact profile, use a strip of constant normal
depth along each treated rail, including straight portions. Choose its
depth during design compilation from clearance and protected supports.
For the convex slot template, investigate depths above R through 2R.
A strip reaching only the radius R can collapse the remaining support.
No interval alone certifies the map. Retain the joint map and field
checks below. A normal support is a restriction of this construction,
not a universal requirement of elasticity. Distinguish multiple incident
walls, movable guides, protected walls and unresolved terminations in
diagnostics. Counting candidate rails does not prove constructibility.

## Meshing recipe

1. Bind the study to its source revision. Derive added treatment cells only
   in the local support of selected edges. Keep refinement of incident
   neighbours local to that support. Separately refine the baseline field
   on the entire body in every direction, including along the rail, for
   convergence studies. Neither operation modifies the design.
2. Use certified restrictions of the saved map with parent identity, span,
   parameter bounds, orientation, face lineage and trace correspondence.
   Prove complete nonoverlapping coverage and identical physical boundaries.
   A band across several parents must respect their actual maps. A second
   fit of the design or a new geometric atlas requires a separate decision.
3. Prove the shared displacement traces on full and partial interfaces.
   Preserve affine fields and verify work, forces and moments. Refine both
   the strip and its incident neighbours towards the contact where needed.
   Check the shared wall beyond the first contact cells. Do not prescribe
   equality of neighbour gradients by default. Keep the two smooth-contact
   conditions within the singular strip and check one-sided stresses in
   every incident volume under the [stress decision](2026-12-26-concave-fillet-stress.md).
4. Reject stale bindings and invalidate derived cells on a changed revision.
   A failed meshing attempt cannot rewrite, replace or invalidate the design.
   This decision introduces no persistent format, product route or waiver.

## Acceptance checks

On a public through-slot check the same design with and without local
analysis refinement, different mesh levels and a failed mesh request.
Compare native and STEP bytes, parent count, incidence, lineage, volume
and exact interface restrictions. Verify that only analysis counts change.
Check the affine elasticity test separately from stress qualification.

Before a loaded test, run a mandatory non-affine smooth field regression.
Use a known physical displacement and independently differentiated stress.
Retain negative controls with neither constraint and with only the kernel
constraint. Check the actual two sets of independent scalar rows after
trace coupling, affine reproduction and convergence of the global stress
norm. Probe multiple directions near contact and all incident neighbours.
Keep the fixed physical probes of the loaded test separate from any
element-relative diagnostic. Record field degree, mesh counts and cost.
An affine patch test alone cannot detect missing contact equations.

On the loaded specimen, include the one-sided limits at all transverse
knots along the shared wall. A small energy or von Mises error cannot
override a failed component check. Report signed values and locations.

Keep an oblique-wall case among the three loaded concave tests. No fixed
number of arc elements substitutes for the field and refinement checks.
