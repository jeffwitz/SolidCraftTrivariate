.. _why-a-good-solid-can-have-a-singular-map:

Appendix: when the polynomial solver permits a boundary zero
=============================================================

**The shared crossing and the compiled straight sweep require regular
maps.** Even one zero of the determinant at a corner rules out a
candidate for either constructor. Follow :doc:`regular-maps` for the
required shape checks, then :doc:`round-and-reuse` to see how the
constructor moves the cells around a fillet. Increasing the quadrature
order cannot fix a collapsed map or make it pass the shared certificate.

This appendix answers a different question. A :doc:`compact pocket
<../tutorials/compact-pocket>` can come with a **declared** rank loss on
its boundary. Can the specific Rust polynomial field still have finite
elastic energy there? The following argument explains what must be proved
for that field. It is not a fallback for either shared constructor.

A defect in the coordinates or in the material?
------------------------------------------------

Imagine fitting a square parameter grid to a disk. Two boundary curves
meet at each corner. On a smooth circle their tangents must lie on the
same line. The two derivatives can no longer span a plane. Extruding the
disk extends each such corner into a parameter edge, even though the
physical cylinder is smooth along it.

.. figure:: ../_static/atlas/disk.svg
   :class: atlas
   :alt: Square grid mapped onto a disk with four tangent corners and extruded into a cylinder.

   Illustrative square-to-disk map :math:`(a,b)\mapsto(a\sqrt{1-b^2/2},b\sqrt{1-a^2/2})` on the centered square of side two. Blue and purple trace the two pairs of opposite sides. At each orange corner A–D, one side of each color meets the other tangentially on the disk. Interior green lines end between corners. Follow a green line to the front rim. Its endpoint continues vertically down the wall at fixed :math:`(a,b)`. Equal parameter steps give unequal angular steps. The dashed orange lines indicate hidden rails. This is a teaching map, not the native rational control net.

This trade allows one central volume under a pocket floor to replace
several regular volumes. See :doc:`../reference/pocket-terminations`.
Classical IGA connects design and analysis through spline maps [IGA05]_.
Here the geometry stays rational while the certified displacement field
uses polynomial shape functions.

One solid, two parameterizations
--------------------------------

Compare the identity map of the unit cube with this map from the
`paired prism tests <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/geometry-plan/README.md>`_.

.. math::

   X(u,v,w)=(u^2+u(1-u)v,v,w),\qquad \det DX=2u(1-v)+v.

For fixed :math:`v,w` the first coordinate increases from zero to one.
Both maps cover the cube once. Only the second has zero determinant
along :math:`u=v=0`. Its inverse stretches distances near that edge.
A physical stress concentration at a re-entrant corner is a different
phenomenon and can occur even with regular maps.

.. figure:: ../_static/atlas/cube.svg
   :class: atlas
   :alt: The same square has either uniform coordinate lines or lines crowded at the lower left.

   Section at fixed w. The orange dot locates the same physical point in both grids. The right graph follows the bottom edge from left to right.

Why missing the edge with Gauss points is insufficient
-------------------------------------------------------

Two displacement gradients enter the elastic energy, each involving
the inverse Jacobian. Only one determinant enters the volume measure.
The resulting stiffness integral must exist for every active basis
function [TJ11]_. Here its density is bounded near the edge by a
constant times :math:`1/(u+v)`. Over a transverse square of side
:math:`\delta` this last function integrates to :math:`2\delta\log 2`.
The integral of :math:`1/(u+v)^2` diverges logarithmically on the same
square. Both functions give finite samples at every interior Gauss point.

Split the square along its diagonal. In the half with :math:`u\ge v`
set :math:`u=r,\ v=ra`. Swap the axes in the other half. The area
factor :math:`r` cancels the growth in the first case [Duffy82]_.

.. math::

   \frac{du\,dv}{u+v}=\frac{dr\,da}{1+a},\qquad
   \frac{du\,dv}{(u+v)^2}=\frac{dr\,da}{r(1+a)^2}.

.. figure:: ../_static/atlas/duffy.svg
   :class: atlas
   :alt: Two fans of parameter lines meet at the singular corner.

   Transverse integration at one rail. The two colors distinguish the integration sectors. No new displacement coefficients are introduced.

The second expression still diverges. **Quadrature cannot repair an
infinite-energy basis.** At a quadratic pole the solver first constrains
the collapsed trace and proves cancellation for the resulting basis.
The :doc:`../reference/singular-maps` chapter gives the proof.

These arguments concern first derivatives in the volume. They provide
neither pointwise stresses at a singularity nor the second derivatives
needed in other formulations [TJ12]_. Try :doc:`../tutorials/compact-pocket`.

Reading guide
-------------

.. [IGA05] T. J. R. Hughes, J. A. Cottrell, Y. Bazilevs (2005).
   `Isogeometric analysis: CAD, finite elements, NURBS, exact geometry and mesh refinement
   <https://www.sciencedirect.com/science/article/pii/S0045782504005171>`_.
   Background on geometry, bases and refinement.
.. [TJ11] T. Takacs, B. Jüttler (2011).
   `Existence of stiffness matrix integrals for singularly parameterized domains in isogeometric analysis
   <https://ag.jku.at/pubs/2011tj.pdf>`_. Second-order problems in one to three dimensions.
.. [Duffy82] M. G. Duffy (1982).
   `Quadrature over a pyramid or cube of integrands with a singularity at a vertex
   <https://doi.org/10.1137/0719090>`_. The reference transformation.
.. [TJ12] T. Takacs, B. Jüttler (2012).
   `H² regularity properties of singular parameterizations in isogeometric analysis
   <https://doi.org/10.1016/j.gmod.2012.05.006>`_. Higher regularity requirements.
