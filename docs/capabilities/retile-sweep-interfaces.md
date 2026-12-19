# Reconnect compressed spline interfaces (analysis copy)

`NurbsBody::retile_compressed(factor, budget)` is opt-in. It takes an
already embedded, audited single-material complex. No recipe, stresses,
positions or feature labels enter the selection. It returns an immutable
analysis copy and a `Splice` per pair: the low ID is retained in the copy,
the high ID retires there only. Keep both source IDs for ancestry. Never
replace the design document, reattach a point condition by old parent
coordinates or silently reinterpret an internal material interface.

## Admitted pair and construction

* Opposed ends on the same axis, full unit sides, identity orientation,
  explicit incidence. No edge segments owned by the pair. Same degrees,
  sweep cubic, transverse knot vectors identical, unit clamped dimensions,
  internal multiplicities equal to degree, at least one interior control in
  each transverse direction. One positive constant gauge change must make
  the complete homogeneous traces coincide. No coordinate matching.
* Map the two parent intervals to the two halves of the output interval,
  concatenate, sharing one control plane and three knot copies. Map every
  side rectangle through the same half-interval injection; keep all design
  metadata. Remove the consumed incidence. Recheck exact contact coverage
  and orientation. Only disjoint pairs, greedy in input interface order.
* For each interior transverse row take the seven consecutive controls of
  the two cubic spans meeting at the splice. Require equal weights **on this
  row**, not across the entire volume. Mark if either end handle incident
  on the splice has length strictly below its own span chord divided by the
  caller's integer `factor > 3`. Use exact squared comparisons. Replace the
  five internal controls by the five sixth-points between the two outer
  controls only if the middle point changes and none of these five is
  active on a nonregular span. No fit or geometric tolerance. Coordinates
  are exact on the stored, possibly approximated, quantized input.
* An incompatible or non-certifiable candidate is skipped. Refuse invalid
  structure, invalid factor, no successful pair, inconsistent remap or
  failed full audit including its conforming span budget. Arithmetic is
  checked: no rounding to meet integer limits. Input remains unchanged.

## Guarantees and limits

The edited rows have no coefficient on the six cavity sides. Clamping,
exact concatenation and affine remapping therefore preserve the exterior
including its parameter traces. The old common face is no longer fixed:
its control net changes while its perimeter remains fixed. For an embedded
cavity with the original valid boundary, positive orientation and the same
boundary degree preserve coverage at regular values. This is not a new
proof of arbitrary input injectivity. Singular spans keep every active
control up to global gauge and affine coordinate change. Reclassify all
spans. The old inter-parent join becomes an **internal C0 knot sheet**;
there is no guarantee of C1 on that sheet, fewer analysis cells, better
conditioning or analysis admissibility. No U-spline extraction or solve is
implied. Knot-span connectivity is not an arbitrary topological flip.

## Checks

`cargo test --locked --offline --profile iter --test retile` runs 50 seeded
rational box pairs with varied IDs, lengths, axes, gauges and reversed
incidence order and copies with cyclic rotation, translation and uniform
scaling. The analytic center shift follows from the middle transverse
rational basis weights 2/3 and 1/2. Test exposed side maps, preserved
lineage, no contact across a gap, invalid orientation and budget refusals.

Build `cargo build --locked --offline --profile iter --example retile_interfaces`.
In the [combined study environment](../../scripts/experiments/material_sites/README.md)
run `python3 scripts/experiments/material_sites/retile_replay.py target/iter/examples/retile_interfaces`
from the checkout for the full archived crossing and transformed copy. The
example emits only an analysis body wrapper. Supply the verified native
feature, factor and budget; never install the wrapper as a host companion.

Named replay: the complete bevelled opening at revision `5d015001…` and
its transformed copy rejoin ten pairs, including both previously flagged
band contacts. Check all cavity exterior control nets up to global gauge,
non-stationary parameterized sheets, identical selections, transformed
coefficients and unchanged lineage. Regression diagnostics only; neither
this check nor the smaller parent count measures stress accuracy.
