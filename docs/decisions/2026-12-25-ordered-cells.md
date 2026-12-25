# 25 December 2026 · Ordered cells and amendment to D2

The owner approved both decisions following the review of `2143d059`.

1. Freeze isolated shape fixes. Build one planar arrangement with ordered
   material histories and assemble its columns before changing the default.
   Keep the height diagnostic and mechanical studies separate. Preserve
   previous qualification workloads until the switch can be audited.
2. Bound displacement and the entire trim envelope by one millionth of
   local feature size. Include incident radii, edge lengths and clearance
   to nonincident contours. Exact on quantized input remains first choice.
   If a lower bound cannot be justified, refuse the approximation.

The implementation retains the pre-existing absolute maximum of 1 µm as
an extra cap for large parts. No quantum floor can raise the relative
budget. The conservative scale for the admitted class is documented in
[material cells](../capabilities/material-cells.md). The old absolute
`--bounded` replay predates this decision and does not qualify against it.
Do not count those results toward the new gate.

A separate switch requires the public STEP gates and migration of legacy
regressions on the intended route. Keep general spline input outside this
switch. Record width and scale failures before changing native storage.
The eight earlier models were synthetic controls. Do not spend the
laboratory holdout on development.
