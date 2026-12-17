# Several cubic directions on one mixed volume

[Protocol](mixed-compatible-lines-protocol.md) a81f5c18.
[Construction](../capabilities/mixed-compatible-lines.md) 43691f34.
Use the same direct sketch plans as f5cccbf7. The test compares two
standalone geometric nets. Neither uses the optional vertex controls.
Both use the same material cells and oriented incidences.

## Faces between different input pieces

Classify a face by the order imposed on all its scalar spline functions.
A face count is neither an area fraction nor an accuracy measure.

| Model | Elements | Direct C⁰ / C¹ / C² | Compatible C⁰ / C¹ / C² | Old → new controls | New support median / max |
|---|---:|---:|---:|---:|---:|
| Original two cuts with round | 523 | 734 / 32 / 216 | 228 / 275 / 479 | 12,840 → 6,535 | 4 / 16 |
| Same cuts before round | 277 | 356 / 4 / 54 | 174 / 5 / 235 | 9,268 → 5,116 | 2 / 16 |
| Equal circular cuts, either orientation | 110 | 149 / 0 / 14 | 82 / 0 / 81 | 3,960 → 2,520 | 2 / 12 |

The original-face gates pass. On the rounded example 754 of 982 joins
now match at least one derivative. The maximum number of elements reached
by one control remained 16. The median rose from two to four. There are
still 64 active functions on a box and 40 on a prism. Counts refer to
homogeneous geometry controls, with no displacement or solver attached.

| Rounded, by normal | Direct C⁰ / C¹ / C² | Compatible C⁰ / C¹ / C² |
|---|---:|---:|
| Sweep | 262 / 32 / 216 | 166 / 29 / 315 |
| Height | 226 / 0 / 0 | 62 / 164 / 0 |
| Depth | 246 / 0 / 0 | 0 / 82 / 164 |

On the 982 faces, 249 move from C⁰ to C¹ and 267 from C⁰ to C².
**Ten lose continuity.** Six C¹ faces return to C⁰ at X = −13.065756 mm
and four C² faces return to C⁰ at X = −10.3712425 mm. The prior smooth
directions can leave incompatible transverse extraction columns at a
station. The planar cuts show these changes, while the improvement in
height and depth requires the full incidence count. Before the round
there are six losses on the same two stations. No circular face loses
an order. These comparisons do not give a monotonic guarantee per face.

On the rounded geometry the remaining 166 sweep creases comprise two
prism incidences, 154 box pairs lacking a common positive homogeneous
first-derivative ratio and ten with incompatible transverse stencils.
The 62 height creases include four prism incidences. On the 58 others
the ratio varies across the face. The current sheet rule keeps a
taper adjoining a prism. None of these failures is a general
impossibility proof. Including temporary cuts would give 265 / 314 / 479
on 1,058 faces, a different denominator.

## Choices explored on the rounded development case

Extracting sweep, depth, then height on these same adjusted fibres left
502 C⁰ joins. Reserving the height and depth stencils first gave 228.
A further trial extended the second derivative of the unwarped rational
top band below the cap. This improved some height joins but blocked
other stencils in depth. It left 392 C⁰ joins. The selected constructor
uses the first-order gauge match under the cap, followed by depth and
sweep. These trials informed the design before the reserved run.

## Generated shapes and reproduction

| Set | Solids | Direct C⁰ / C¹ / C² | Compatible C⁰ / C¹ / C² |
|---|---:|---:|---:|
| Development | 100 | 5,300 / 300 / 0 | 3,100 / 1,300 / 1,200 |
| Reserved | 20 | 1,060 / 60 / 0 | 620 / 260 / 240 |

All twenty reserved shapes passed with no individual loss in the count
of smooth faces. Each set is a family of transformed diamond pairs with
two cap choices. Repeated connectivity explains the repeated counts.
The tests do not represent unrestricted sketches, arbitrary triangular
stars or a general U-spline admission theorem.

[Raw face ledger](mixed-compatible-lines.txt) for rounded (0), plain (1)
and the first circular orientation (2). S records give model, elements,
old and new control counts and new median and largest support. F records
give model, normal axis (sweep 0, height 1, depth 2), both parents, both
working elements, old and new orders. Exclude rows with equal parents.
Use the same inputs as the [direct run](direct-uspline-protocol.md).

At 43691f34 run these tests in order.

    cargo test --release --test mixed_sweep --locked -- --include-ignored --nocapture --skip post::lines::reserved
    cargo test --release --test mixed_sweep --locked -- post::lines::reserved --include-ignored --nocapture

The first command passed 24 tests including both circular orientations,
the analytical volume checks on the direct geometry and negative cases.
The second passed the reserved generator. Point inversion on the original
rulings is an independent interior check. The material equality argument
is the monotonicity proof in the capability specification. No elapsed-time
or stress claim is made.
