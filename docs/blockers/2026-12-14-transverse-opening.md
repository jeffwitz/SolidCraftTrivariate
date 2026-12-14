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
