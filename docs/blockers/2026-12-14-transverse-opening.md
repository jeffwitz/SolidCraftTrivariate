# Transverse spline opening after a crossing and an outer fillet

The crossed 40 mm sweep with the 2 mm top perimeter treatment has a
seven-edge front opening. All seven host pairs resolve to the original
entry wall and the same transverse profile. The 2 mm trial failed before
radius feasibility was evaluated.

* NativeFeature::cap_edit on the resolved profile returned
  native_feature_unknown_contour for either cap side. The profile belongs
  to a transverse operation, outside the base sketch cap registry.
* Direct edit_cap on the wall feature returned native_cap_no_plain_span
  for both sides. The synchronized sweep cells terminate at different
  depths along the through-hole wall. The upper end treatment is already
  present. Relabeling the front as the top would change the operand.

Next construction: restrict the incident columns at a common inward depth
in the recorded entry frame. Reconcile nonmatching traces locally at the
profile extrema, certify the spline normal offsets and the transition
volumes, then reconnect on partial interfaces. Preserve the existing
upper treatment and crossing. Check independent volume, replay and
oversized-radius rollback. A new persisted operation would require owner
approval if the existing cap descriptor cannot encode the entry unambiguously.
No host Boolean fallback or automatic radius change.

## Front band experiment

An isolated front slice between y = -25 and -21 mm, reoriented as
(x, z, -y) with the transverse end intervals reconciled, passed exact
structure validation. Both native treatments then stopped at
`cap_treatment_offset_approximation_failed` even with 0.01 mm, before
attempting to reconnect to the rest of the stock. See the
[edge report](../reviews/crossed-edge-selection/README.md).
The neighboring through cut introduces a shared projection extremum. On
the lateral profile the final control displacement at one such event is
(0.000001, -0.000034) mm and the outgoing displacement is
(0.8959035, -0.130397) mm. The small position error budget does not
guarantee a compatible tangent. Next isolate the first failed offset
certificate and qualify a tangent-aware fit for new synchronized profiles.
Do not silently regenerate existing saved profiles or weaken APPROX.

## Shared slope experiment

Replayed the original two sketch definitions with the tangent-aware graph
fit and the upper perimeter treatment. The two failed normal fits on the
old front wall were on the first cubic of sweep/39 and sweep/42. At
0.25 mm, fitting each span independently with its own rounded endpoint
normals now succeeds. This test isolates the normal fit, not the solid.

The temporary 4 mm front slice in the entry frame (18 parents, 82 spans)
passed structure validation. Both the chamfer and fillet still failed at
0.25, 0.1 and 0.01 mm with an exact negative Jacobian on sweep/10, first
span, at the left turn of the opening. The initial handle there moves
0.0000000625 mm longitudinally and -0.035014 mm transversely. At the
turn, the two halves of the wall meet a third patch along a T junction.
The stock-aligned continuation into the neighboring section folds.
Do not attempt to solve this by reducing the default radius, changing
the selection, or increasing the Jacobian proof depth.

Next construction to evaluate separately: a local collar around the true
turn, with an interior seam aligned with the material normal rather than
the sweep projection. Its outer traces must reconnect to the neighboring
parents, with compatible partial intervals and unchanged first treatment.
A positive certificate for that collar and for its transition is still
needed. No host fallback or change to the saved body.

## Follow-up

The [quadratic T transition](../capabilities/transverse-profile-cut.md#whole-lateral-opening-on-a-synchronized-sweep)
resolves the reported fold for whole-opening edits in the admitted class.
A single rim segment remains unsupported. The preceding failures describe
the former construction.
