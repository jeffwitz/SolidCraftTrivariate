# Can an offline U-spline conversion replace sketch planning?

[Protocol](post-uspline-protocol.md) 19f67f0f, implementation 7d8c7584.
[Method and definitions](../capabilities/post-uspline.md). No production switch.

The **geometry** can be recovered independently for all these mixed sweeps.
The same is not true of **smoothness across existing interfaces**. On the
two equal-radius circular cuts, only two C² faces occur, both introduced by
temporary subdivision. All 163 faces between different input pieces stay C⁰.
A C⁰-only layout is insufficient evidence of useful continuity restoration.

## Results

Counts are positive-area face pairs after closure. An original join can
correspond to several face pairs. The last column excludes cuts *within*
one input piece. The control counts are geometric four-vectors, not
displacement degrees of freedom.

| History | Pieces → elements | C⁰ dimension → controls | Median / largest support in elements | All C⁰ / C¹ / C² | Between pieces C⁰ / C¹ / C² |
|---|---:|---:|---:|---:|---:|
| Two spline cuts | 225 → 277 | 10976 → 9872 | 2 / 16 | 423 / 4 / 41 | 398 / 4 / 12 |
| Plus perimeter round | 449 → 523 | 18950 → 15142 | 2 / 16 | 904 / 35 / 119 | 835 / 35 / 112 |

On each circular control, remove the vertex and separation guards just
for diagnosis. Among 103 sweep faces, two involve prisms. On the other
101, the independent derivative test finds 19 sign or zero mismatches
and 82 inconsistent component ratios. Even a separate positive length
ratio at every face cannot reproduce these **particular** cubic maps with
C¹ sweep joins. A different representation of the solid is still possible.
Fourteen box faces pass the unrestricted first derivative test in the
other two directions. The conservative layout retains two.

Both spline histories and both circular orientations passed the exact
coefficient, interior-point, basis and volume tests. All 100 development
and 20 held-out diamond bodies passed recovery, including both perimeter
states. Between original pieces, 50/100 and 10/20 have some C¹ and none
has C². Totals across these bodies are respectively 5300/300/0 and
1060/60/0. Counting subdivision-only faces would report some smoothness
on 100/100 and 20/20. The corner geometry and limited test family matter.

## Cost on this machine

Intel Core Ultra 5 228V, Linux x86-64, rustc 1.99.1, locked release,
256 codegen units, incremental build. Single sequential process. Each entry
in seconds is the median [minimum, maximum] after warmup. The postprocessing
clock excludes replay. [Five runs and warmup](post-uspline-times.txt).

| History | Original replay | Preparation | Extraction and checks | Whole postprocess |
|---|---:|---:|---:|---:|
| Plain | 0.687 [0.631,0.777] | 0.876 [0.865,0.947] | 0.322 [0.308,0.355] | 1.215 [1.182,1.281] |
| Rounded | 0.786 [0.760,0.981] | 1.731 [1.657,1.875] | 0.716 [0.654,0.731] | 2.444 [2.364,2.599] |

Reproduce with the commands in the capability sheet. Remove the cached
body from the input. For the plain prefix keep only the first entry in
edits. The world frame, section and edit parameters are identical to the
archive. The two timing input SHA256 hashes in prefix order are
9138f600baf235696252e053f5b2ad142aab0549a4e9154cf17549cf2db0a580 and
3233ebe468ecf8f87f2c9c89b0b11bdfca9f4954117173bc2474a6b2196b2133.

A new sketch fit with shared derivatives needs its own validation. This
result says nothing about simulation accuracy or arbitrary solids.
