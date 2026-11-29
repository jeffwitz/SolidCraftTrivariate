# Matched bracket upper rails

Baseline ce9473e4. SolidCraft selected ten boundary segments on the matched
36-chart bracket, meeting at (0,0,40) mm. The two rails have lengths 60 and
50 mm. Reproduce both ribbon commands on a fresh copy of the document with
the same ten edges. Preserve the two through-holes and the 36 logical charts.

The independent STEP oracle reads the original, chamfered and filleted solids
with Open CASCADE. At depth d from the top, the excluded section is the union
of two strips of width s(d). Its area is 110s − s² in square millimetres.
For setback r, s(d) = r − d for a chamfer and
s(d) = r − sqrt(2rd − d²) for a fillet, for 0 ≤ d ≤ r. Both vanish below
this band. Check the resulting volume loss within 0.00002 cubic millimetres,
membership on both sides of each rail and of the miter, both bore centers,
one connected valid closed shell, and unchanged stock extents.

Run with SCT_STEP_DIR pointing to sharp.step, chamfer.step and fillet.step,
and SCT_RADIUS_MM matching the positive size used by both commands:

    QT_QPA_PLATFORM=offscreen freecadcmd tests/regressions/bracket_top_rails/step_oracle.py

For the upper and lower inner return use SCT_RAIL=inner-top or inner-bottom.
The selected design arc continues along both tangent wing edges. At depth d
the removed area is (82 + 3π)s(d) + πs(d)²/4. The 82 mm is the sum of the
two straight runs, and 3π mm is the arc length at the original radius of 6 mm.
The oracle probes both sides of the return at five angles and both tangent runs.

## End face after successive treatments

The captured `end-face-after-fillet.json` supplies the root, the two
successful native edits in order and the failing 0.25 mm request from the
desktop. The same selection also exercises a fillet. The end section has
two right corners, two 135-degree corners and a tangent quarter-circle of
radius 2 mm. For an inward offset of distance s ≤ 0.25 mm, its removed area
is P s − B s², where P = 84 + √32 + π mm and
B = 2 + 2 tan(π/8) + π/4. Integrating through the treatment depth gives
expected volume losses of 2.8811294590 mm³ for the chamfer and
1.2392564047 mm³ for the fillet. Both operations must preserve the existing
bore and the solid outside the end band.
