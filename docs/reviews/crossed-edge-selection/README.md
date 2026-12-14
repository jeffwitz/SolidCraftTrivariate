# Single-edge reception on the crossed spline part

Engineering regression on the saved 40 mm cut with its upper perimeter
fillet. Native revision SHA-256
`f27ddb559065e8d173116420a9c7a5b6489552ab35319b9d320f0eec465d56f8`.
The [edge list](edges.csv) includes face ordinals and midpoint coordinates
for locating the edges on this revision only. The 382 kernel edges include
seams. SolidCraft reports 376 displayed edges. Neither count is a count
of independent design operations.

Run on the matching sidecar and the JSON object returned by SolidCraft
body_topology for that body. The last two arguments are the numerator
and denominator in mm. Repeat with 1 2 and 2 1.

```sh
cargo run --profile iter --example crossing_edges -- "$SIDECAR" "$TOPOLOGY" 1 4 > edges.csv
```

This probes the native single-pick dispatch on independent copies, with
treatment of the entire contour disabled. Equal cap selections reuse the
same result. It tests structural validation, orientation and presentation
export after changes. It does not simulate UI picking, plugin time limits,
host measurement or persistence for every row. The tracked CSV adds
location, broad face families and the prior 2 mm fillet outcome on d5c88a41.

| Native result for fillet and equal-distance chamfer | Edges |
|---|---:|
| Accepted lower exterior sides, previously refused | 4 |
| Already treated as a whole upper contour | 98 |
| Opening on transverse wall | 7 |
| Partial selection of a non-stock contour | 12 |
| Vertical segments without a plain upright span | 8 |
| No stock corner identity | 20 |
| Planar partition seams | 2 |
| Other pairs outside the cap selector | 231 |

The three sizes produced the same classification. Of the last 231,
190 connect surfaces of the upper band. A selector refusal is not a
clearance verdict. On the upper perimeter, replacing the **entire**
treatment at 0.5 mm succeeded natively for both operations. This is
different from changing a single side. No radius or selection is silently
changed.

A separate diagnostic extracted the front 4 mm of the crossing in its
entry frame. The isolated band passed structural validation. Fitting the
spline wall offset failed for both operations at 0.5, 0.25, 0.1, 0.05 and
0.01 mm. In the stored profile, adjacent endpoint control vectors at
x = 20.749158 mm give a tangent turn of roughly 80 degrees near z =
34.736725 mm. A position bound on the synchronized cubic alone does not
control the tangent. This finding does not prove which piece fails first
or authorize modifying an existing body.

SolidCraft CLI plugin.run, 0.6.18 with the isolated profile from the
[cap reception](../../capabilities/transverse-profile-cut.md#end-treatment-above-a-crossing).
Each run started from the same saved upper fillet and used a single edge.
The reopened documents have one shell. SMLib surface warnings persist.

| Snapshot edge | Applied | Reopened volume (mm³) |
|---|---|---:|
| 0 | Fillet 2 mm | 166887.792099 |
| 8 | Chamfer 0.25 mm | 166926.480027 |
| 9 | Fillet 0.5 mm | 166926.420430 |
| 10 | Fillet 0.5 mm | 166924.676790 |
