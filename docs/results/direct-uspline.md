# Smooth runs chosen before extrusion

[Protocol](direct-uspline-protocol.md) 2ddeea8d. Implementation 3bef42df.
Compare [direct sketch construction](../capabilities/direct-uspline.md)
with the [offline baseline](post-uspline.md). Both use the same local
U-spline extraction. Only the direct path can change the fitted sketch
between events. Both recheck the original whole-interval bound.

## Face counts

Count each positive-area pair in the conforming view **between distinct
input pieces**. Exclude every cut through a single piece, including the
two smooth joins added inside pieces in the circular control.

| Input | Offline C⁰ / C¹ / C² | Direct C⁰ / C¹ / C² | Geometric controls before → after |
|---|---:|---:|---:|
| Two equal circular cuts, either orientation | 163 / 0 / 0 | 149 / 0 / 14 | — |
| Original spline cuts | 398 / 4 / 12 | 356 / 4 / 54 | 9872 → 9268 |
| Plus perimeter round | 835 / 35 / 112 | 734 / 32 / 216 | 15142 → 12840 |

Both declared increase gates pass. This does **not** make a fully smooth
model. On the rounded example 734 of 982 face pairs between pieces stay
C⁰. The 523 elements include the two triangular prisms closing the pocket
tapers. The full view with internal cuts has 810/32/216 faces. The plain
view still has 277 elements and 409/4/55 faces. Median and maximum support
are 2 and 16 elements on both histories. These geometric controls have a
different role from the earlier 352 control vectors of a field that still
needed the old maps.

All 100 development and 20 reserved polygon bodies passed the recovery
checks. Exactly 50 and 10 had smooth joins between pieces. The counts
5300/300/0 and 1060/60/0 did not improve. Inserted smooth joins do not
count as a gain. The algorithm preserves the sketch corners of the diamonds.
In particular, it does not systematically produce C² joins.

## Independent checks

The direct volumes in cubic millimetres are 167146.267650 and 166928.724813.
The respective independent references are 167146.483877 and 166928.941040
with a 1 mm³ limit. Both circular orientations give 485777.612641 and pass
the independent cylinder-overlap formula with a 2 mm³ limit. The seeded
volume and round loss gates also passed. All generated cases include
exact homogeneous recovery and independent evaluation inside every element.
A fit within tolerance is not the same as pointwise equality of the old
and new designs. No mechanical field or stress was measured.

## Time

Same machine and compiler settings as the offline baseline. Seconds after
one warmup, five runs. Medians [min, max]. The complete clock includes sketch
fitting, planning, working mesh preparation, extraction and validation.
[Raw readings](direct-uspline-times.txt). The replay column in the raw
output measures direct sketch planning with the --direct flag.

| Input | Sketch plan | Working mesh plus extraction | Total |
|---|---:|---:|---:|
| Plain | 0.874 [0.866,0.904] | 1.089 [1.072,1.102] | 1.962 [1.942,2.006] |
| Rounded | 1.007 [1.002,1.029] | 2.497 [2.485,2.564] | 3.499 [3.492,3.593] |

The plan can be kept for later extraction. For reproduction use the
[direct example](../capabilities/direct-uspline.md) with the same input
prefixes as the baseline. These measurements do not cover GUI latency.
