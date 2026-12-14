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
