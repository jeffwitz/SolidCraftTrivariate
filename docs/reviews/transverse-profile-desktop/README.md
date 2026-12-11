# Closed profile removal on a pocketed part

## Desktop reproduction on the saved part

SolidCraft 0.52.0 with Trivariate 0.6.2, isolated graphical desktop.
The input was a copy of the saved 8 × 8 × 5.25 mm part with its five-parent
blind pocket and opening fillet. Its SHA-256 was
`f8cc39734129b6395ea3e4ed0b9d7a6de5327c483303642f2b73dbb6ea569a24`.
The original remained closed in the test instance.

Pick the exterior x=0 face at (0,3,2) and attach a sketch. Its axes in this
document are (0,−1,0) and (0,0,1). The host projects eight existing boundary
curves into the sketch and creates one projection link. Draw one of the
following profiles in sketch coordinates, finish the sketch and run the
plugin Extrusion with operation Cut and depth 0.5 mm towards +x.

| Authored profile | Geometry (mm) | Observed refusal |
| --- | --- | --- |
| Periodic closed cubic fit spline | (−4.625,1.75), (−4,1.25), (−3.375,1.75), (−4,2.25) | `blind_pocket_entry_face_not_cap` |
| Rectangle | Diagonal (−4.5,1.25) to (−3.5,2.25) | `a native through cut takes a sketch with exactly one circle` |
| Rounded rectangle | Same rectangle, radius 0.125 on each corner, four lines and four circular arcs | Same circle-only refusal |
| Offset rectangle | Diagonal (−1.5,1.25) to (−0.5,2.25) | Same circle-only refusal |

Each profile is disjoint from the previous pocket. All four failed commands
preserved the measured volume of 331.28227036647536 mm³.
On success the expected volume removal is 0.5 mm³ for either rectangle, and
0.5 × (1 − (4 − π) × 0.125²) mm³ for the rounded rectangle. The finished
sketch reports two host profiles, including the projected exterior face.

## Independent volume oracle

On disposable copies of the saved sketches, SolidCraft's separate SMLib
extrusion returned one closed solid in each case. The profile was selected
by a sketch point inside its authored boundary; extrusion used the negative
sketch normal and a distance of 0.5 mm. SMLib's measured remaining volumes
were 330.80570786647536 mm³ for the periodic spline, 330.78897667386923 mm³
for the rounded rectangle, and 330.78227036647536 mm³ for the offset
rectangle. These measurements provide references for the native operator.
