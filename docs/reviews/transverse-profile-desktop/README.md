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

## Desktop acceptance of plugin 0.6.3

The release component was built from `df0825ad` (package SHA-256
`ab170716b106e649d6063f257d79ddbf0e862081516f24e8adb764a2396fa7fd`).
SolidCraft 0.52.0 reopened each saved sketch in a separate graphical session.
Extrusion → Cut created a native revision on the original pocketed stock.
The host's committed output, the independent SMLib cut of the same sketch
and OCCT's adaptive integral on the embedded STEP gave the following
remaining volumes in mm³. All five STEP bodies passed OCCT 7.8.1's
validity and closure checks and contained one solid.

| x=0 sketch and depth | Parents | Native plugin in SolidCraft | Independent SMLib | STEP in OCCT |
| --- | ---: | ---: | ---: | ---: |
| Periodic cubic fit spline, 0.5 |14|330.99633286647514|330.99633286647537|330.9963328664751|
| Four cubic control splines, 0.5 |14|330.7989695852253|330.79896958522545|330.7989695852252|
| Rectangle with four radius-0.125 corners, 0.5 |14|330.78897667386906|330.78897667386923|330.7889766738690|
| Rectangle, 0.5 |14|330.78227036647525|330.78227036647536|330.7822703664751|
| Periodic cubic fit spline, through 8 |9|326.7072703664752|326.70727036647537|326.7072703664753|

For the periodic spline, the four fit points in the attached sketch are
(−1.375,1.75), (−1,1.25), (−0.625,1.75) and (−1,2.25). The rectangular
profiles use opposite corners (−1.5,1.25) and (−0.5,2.25). For the four
cubics, the endpoints are the corners of a square of half-width 0.4375
centered at (−1,1.75). Each cubic's two interior controls are at one
quarter and three quarters along its side, displaced 0.109375 mm outward.

`scripts/check_native_feature_document.py` replayed the saved revisions and
verified the displayed STEP DATA against the regenerated native body. All
five histories preserve the blind pocket, its opening fillet, and the final
transverse cut. The launcher was opened in a fresh desktop profile and the
periodic spline result measured again. The demonstration home view looks
towards both openings. Only that view differs from the audited source
document; the embedded STEP blobs and the design definition are unchanged.

For the intersecting case with y in [3.5,4.5], z in [3.5,4.25] and depth
4 mm, the native path returned `transverse_profile_no_certified_separator`.
Measurements before and after the refusal were identical. SMLib's independent
reference volume is 328.76057610522065 mm³; this case remains outside the
native construction.
