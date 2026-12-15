# Crossed study after joint split changes

Engineering counterexamples for the [transition experiment](../capabilities/tip-transition.md).
All calculations use the offline rational mixed balance trial at weight one.
The selector and mixed terms are recomputed from each atlas, so the effect
includes changes of approximation and stabilization. The old CAD feature
is unchanged. The four isolated rectangular charts were not spliced into
the curved base.

At q12 the original 29,112 free displacement unknowns become 29,262.
The two disjoint triples change six of 86 parents. There are 16 extra
controls, 501 spans and 622 certified integration cells. The q12 integrated
volume of the six parents is 5296.2538123061 mm³ on both partitions.
The loaded area remains 3066.9478419275 mm². The same 1,258 face pairs
are sampled. Compare the maximum absolute von Mises difference from
opposite sides at 5 by 5 Gauss points and the area-weighted RMS traction
jump. Internal surfaces move, so these are not identical physical samples.

| Trial | Max jump MPa | Interface RMS MPa | Loaded surface RMS MPa | Local traction defect MPa |
|---|---:|---:|---:|---:|
| Original q12 | 2.450 | 0.05463 | 0.10797 | 0.313 |
| Positive sweep only, receiver width q12 | 2.269 | 0.04051 | 0.10938 | 0.313 |
| Both receiver widths q12 | 3.933 | 0.04332 | 0.12592 | 5.366 |
| Both bounded q8 | 0.955 | 0.03034 | 0.11277 | 0.380 |
| Both bounded q12 | 0.955 | 0.03029 | 0.11277 | 0.380 |

At the negative sweep tip the receiver is about 22.43 mm wide and the
source is 0.066 mm wide. Receiver-only scaling transfers the peak to
another face. Limiting excursion to the source width brings the q12 jumps
on 349/357 and 549/569 from 2.249 and 2.450 to 0.403 and 0.299 MPa.
Four of the eight changed interparent pairs worsen. The highest sampled
jump moves to 387/389 inside a different parent. The projected residual
is 3.32e-10. The local traction test at (−13, −13, 50) still fails the
0.1 MPa gate. Von Mises there is 2.279 MPa versus 2.141 in the radius
2 mm order 7 conditional submodel. This submodel depends on the transferred
displacement and is not a global oracle.

**Sampling limitation.** Rechecking the same q12 fields on a 12 by 12
face grid gives 4.043 versus 3.033 MPa, both on 549/569. The interface
RMS changes from 0.06255 to 0.03814 MPa. The coarser screen misses
a peak near the edge. Neither grid establishes a continuous maximum.
The full tensor jump on that face increases from 6.73 to 7.67 MPa.

Keep both failed variants offline. Investigate resolution and skew on
the adjacent internal knot before considering deployment. No approval
or design format change requested.
