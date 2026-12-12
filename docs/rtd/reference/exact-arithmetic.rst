Exact arithmetic and rational geometry
======================================

Integer storage does not restrict a NURBS solid to integer positions.
SolidCraft stores homogeneous coordinates: integers encode rational
coordinates and relative weights, while algebraic refinement can preserve
the represented map exactly. This supports reproducible equality checks and explicit
refusals when an exact construction cannot be represented. It does not make
every geometric operation rational, nor prove material validity by itself;
see :doc:`proof-contract`.

What a control record means
---------------------------

The authoritative
`NurbsVolume <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/nurbs_volume.rs>`_
stores degrees, three knot vectors, a tensor shape and controls
``[X, Y, Z, W]`` in ``i64``. A control's Euclidean position is
:math:`(X/W,Y/W,Z/W)` and its weight is :math:`W>0`. With tensor-product
B-spline basis functions :math:`N_a`, the volume map is

.. math::

   F(u,v,w)=\frac{\sum_a N_a(u,v,w)(X_a,Y_a,Z_a)}
                     {\sum_a N_a(u,v,w)W_a}.

The numerator already contains weighted positions. Multiplying **all**
homogeneous controls by the same positive factor preserves this entire map.
Rescaling individual controls independently generally changes the relative
weights and the shape, even though each Euclidean control position stays
unchanged.

.. figure:: ../_static/kernel-figures/rational-controls.svg
   :target: ../_static/kernel-figures/rational-controls.svg
   :alt: Integer homogeneous controls represent rational positions; a common gauge changes storage without changing geometry.
   :width: 100%
   :figclass: kernel-figure

   Positions, relative weights and one common homogeneous gauge have
   different roles. The drawing illustrates the representation, not a
   geometric validity certificate.

Knot parameters use normalized
`Ratio <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/constraint_system.rs>`_
values with ``i128`` numerator and denominator. They are dimensionless;
physical positions are in millimeters. The active parameter intervals come
from the parent's knots and need not be the unit cube. Temporary extracted
Bézier views carry their original parent intervals, as explained in
:doc:`persistent-volumes`.

Intermediate precision and final storage
----------------------------------------

The shared exact spline operations use ``BigRational`` intermediate values.
The encoder in
`src/exact/vector.rs <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/exact/vector.rs>`_
takes a common denominator over the complete homogeneous net and removes
the common integer divisor before checking ``i64`` storage. A large common
gauge is therefore not mistaken for intrinsically oversized coefficients.
The remaining primitive coefficients must still fit; knot results must fit
their ``i128`` ratio representation. Degree, control-count and extraction
budgets also remain finite.

An unrepresentable result is an explicit arithmetic or budget refusal, not
an invitation to round the last coefficients. Arbitrary-precision work
removes intermediate rounding; it does not remove final storage limits or
computational cost.

A circle need not store an irrational weight
--------------------------------------------

Consider a quadratic rational Bézier quarter-circle with planar homogeneous
controls

.. math::

   H_0=(1,0,1),\qquad H_1=(1,1,1),\qquad H_2=(0,2,2).

Its Euclidean controls are :math:`(1,0),(1,1),(0,1)`, with weights
:math:`1,1,2`. Expanding the quadratic Bernstein basis gives

.. math::

   x(t)=\frac{1-t^2}{1+t^2},\qquad
   y(t)=\frac{2t}{1+t^2},\qquad 0\leq t\leq1.

.. figure:: ../_static/atlas/circle.svg
   :class: atlas
   :alt: Equal parameter steps differ along two coincident unit quarter circles.

   The orange point marks half the parameter interval. Dark dots show increments of ⅛. Both control polygons are identical after projection, but the weights change how quickly the curve moves.

Direct substitution gives :math:`x^2+y^2=1`, with the required endpoints
and tangents. All stored data are rational. At :math:`t=1/2` the point is
:math:`(3/5,4/5)`.

The familiar symmetric representation with weights
:math:`1,\sqrt{2}/2,1` reaches a different point at that same parameter.
The two parameterizations describe the same circular arc with different
parameter speeds. This example does **not** obtain rational weights merely
by multiplying the symmetric net by a common gauge. It also does not imply
that arbitrary prescribed endpoints, frames and parameterizations admit
the same rational construction.

What “exact” covers
-------------------

Exactness refers to the accepted rational input. It cannot retroactively
make an already rounded measurement exact. The
`tolerance policy <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/tolerance.rs>`_
defines a host quantization quantum of :math:`10^{-6}` mm and a default
certified approximation envelope of :math:`10^{-3}` mm. These have different
purposes; neither replaces the intake contract of a particular family.
For example, the polygonal recipe accepts integer-millimeter vertices,
whereas NURBS records carry their own rational data.

Rational storage is compatible with ordinary floating-point evaluation for
display or numerical solution. The important distinction is the contract:
rounded values cannot silently replace the exact authoritative data used
by an equality proof. Conversely, a floating-point interval algorithm can
produce a rigorous bound when it encloses every rounding step; the spatial
certificate uses that approach.

Geometry can also require values outside the rational number field. For a
planar curve :math:`C`, a unit normal involves
:math:`(-C'_y,C'_x)/\sqrt{(C'_x)^2+(C'_y)^2}`. Rational curve coordinates
therefore do not automatically give rational unit normals or exact rational
offsets. The current native straight-edge
`treatment contract <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/embedded-edge-treatments.md>`_
requires rational orthonormal metric directions and refuses unsupported
irrational frames. General curved offsets need their own exact family or
an explicitly bounded approximation method; that is not already provided
by accepting NURBS input.

Transform the representation without splitting the solid
--------------------------------------------------------

The algorithms in
`src/exact/spline.rs <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/exact/spline.rs>`_
perform exact knot insertion, degree elevation and supported knot removal.
Removal inverts insertion and verifies the result by exact reinsertion.
It succeeds only when the represented map can be retained; it is not
tolerance-based simplification. These operations apply within the native
degree and storage bounds, rather than only to degree-one curves.

Insertion creates more coefficients and spans inside a persistent parent.
Bézier extraction makes temporary views for proofs and consumers; neither
requires new persistent solids. A neighbor with different knots can still
have the identical trace, checked through common temporary refinement and
rational identities; see :doc:`exact-interfaces`.

Finally, degree :math:`p` and interior multiplicity :math:`m` give the
generic continuity :math:`C^{p-m}` of the spline basis. Particular controls
can make the actual map smoother, provided its denominator stays nonzero.
Changing a multiplicity alone does not establish a tangent fillet, a
regular volume, or continuity of an analysis field across separate parents.
:doc:`embedded-edges` explains the explicit derivative checks used for the
prepared-edge construction.
