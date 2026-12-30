# Further diagnostic after inspecting the shoulder controls

The [frozen study](../public-fem-replay-protocol.md) remains unchanged.
The initial field comparison already showed that grading towards the finish
can help more than grading along the arc. On this same case, surface data
were used to design the test with extra knots. This is an explanatory
follow-up. Do not select or tune a grid using its outcome.

Before evaluating the stresses inside the solid, prescribe the following
additional stations. From both contacts and the internal station, start
seven rays at -75°, -50°, -25°, 0°, 25°, 50°, 75° from the inward normal
in the meridian, towards the increasing angle tangent. Probe along each
ray at 0.01, 0.001, 0.0001 and 0.00001 times the fillet radius. Include
the straight wall just beyond each contact at absolute arc length
corresponding to 0.1°, 0.01° and 0.001°. Keep the original three azimuths.
No omission or averaging at a junction is permitted. Preserve the parent
address of the sample. Record any failure to invert the map.

Use the same clamped axisymmetric solve that first meets the frozen
resolution check, with an extra doubled grid for sensitivity. Check the
inverse analytically on the circular band and the straight rectangles.
Compare all cylindrical stress components, largest principal stress and
von Mises. Report maxima as fractions of the original reference peak,
including values above the original limits. Keep these diagnostics
separate from the frozen arc metrics. A finite set of directions cannot
prove derivative continuity or establish an error bound in a volume.
