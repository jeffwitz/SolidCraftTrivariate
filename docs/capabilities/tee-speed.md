# Moving a split at a partial interface (offline diagnostic)

Run `PYTHONPATH=scripts python scripts/experiments/tee_speed.py STUDY`.
The native feature and the study cell domains supply all inputs. Rebuild
the maps from controls, ignoring any displacements. The ordered trials
are incident cell triples, not distinct design junctions.

For each interparent pair, try both directions and each tangential
edge with an aligned adjacent cell of the receiving parent. Require
matching intervals on the two other axes. In receiving coordinates
r points inward and y continues into that adjacent span. Resolve
the outgoing physical derivative of the source as a vector in the
adjacent frame, using the one-sided derivative **beyond** the old split.
Fit a positive constant speed a from the ratio of y and r coefficients
at nine interior points. A third component or variable scale can spoil
alignment. Check the complete derivative at 17 other samples (the
midpoint is shared) and compare a secant on the composed map.

For old widths L and R, set the new position of the split to
R a r (1−r)²/(1+a r)² relative to its old position. Extend linearly
to either end of the interval [−L,R]. This triangular coordinate change
fixes both ends and is the identity on the entry and exit faces.
Since t/(1+t)² ≤ 1/4 for t ≥ 0, its two slopes in y are positive,
at least 3/4. The image of the combined two spans is unchanged.
The new transverse derivative at the split samples the next chart
with velocity a. The old knot can now lie **inside** a moved cell.
A solve would require integration split at its preimage and compatible
maps on neighbouring strips. No new native parents are written.

Report already aligned directions at sine ≤ 1e-8. Reject an edge
fit above relative discrepancy 1e-8 or secant discrepancy 1e-6,
or when the minimum absolute determinant after normalizing each column
drops on the receiving edge. These are exploratory floating screens.
Even a successful edge test proves neither face compatibility nor
mechanical accuracy. A singular sampled frame does not qualify.
Run `python -m unittest discover -s tests -p test_tee_speed.py`
for 50 generated tilted charts, independent angle checks, monotonicity,
rigid transformations, rescaling, forbidden directions and shear.

The faces array also reports the minimum absolute normalized determinant
on each side and maximum relative error of fitting opposite outward
columns with one least-squares scale on 7 by 7 open-face Gauss points.
The edges array tests interparent sliding only. Neither array uses load,
solution, stress, or a fixture-specific selector.
