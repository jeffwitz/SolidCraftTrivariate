Why a small cell can be a good cell
=====================================

Shrink a fillet. The cells next to the arc get smaller. Is that a reason
to replace them? **No. Check how much they stretch in one direction
relative to another.** This is why the constructor moves the neighbouring
controls as well as the circle centre.

.. figure:: ../_static/atlas/scale-and-shape.svg
   :class: atlas
   :alt: Three sections at the same scale. The half-size cube and the thin slab have equal volume, but their longest to shortest stretch ratios are 1 and 64.

   All three maps start from a unit cube. The drawing shows the same
   central section in each, at the same scale. The lengths under each
   section include the depth into the page. B and C have the **same
   determinant**. Only B preserves the proportions of A.

Read the two tests together
---------------------------

Imagine drawing a tiny sphere in the parameter cube. Up to first order,
the map turns it into an ellipsoid in the solid. The derivative **J**
answers two different questions:

* **Is the map oriented and locally invertible?** The sign of
  ``det J`` gives orientation and its magnitude gives the local volume
  factor. We require a strictly positive value, not a value close to one.
  Halving all three lengths divides the volume factor by eight.
* **Can the map flatten the sphere?** Divide the longest axis of the
  ellipsoid by its shortest. This is the spectral condition number
  ``κ₂(J)``. Halving all lengths leaves it unchanged. In C the long
  direction measures 2 and the short one 1/32, so the ratio is 64.
  The map is invertible but too distorted for these constructors.

For the :doc:`compiled straight sweep <../reference/certified-sweeps>`
and the :doc:`shared crossing <construction>`, the constructor must prove
**positive weights, det J > 0 and κ₂(J) ≤ 50 everywhere on each closed
unit span cube**. This includes the faces, edges and corners. A regular
interior sample cannot stand in for that proof. The limit applies to
these profiles, not to all CAD or to the assembled stiffness matrix.

Why does distortion matter for analysis? To recover a physical gradient
from a parameter derivative, the solver uses the inverse transpose of J.
For B it multiplies all components by two. For C it multiplies one by 32
and divides the other two by two. Errors in some directions are amplified
much more than in others. That is what the ratio measures.

Why specify the unit cube? A parent can contain long and short knot
intervals. Each nonempty span is restricted and rescaled to its own
unit cube before the test. Differentiating with respect to the whole
parent's coordinates instead changes the column scales of J. It can
change the reported ratio without moving the solid.

Build room for the cells before solving
---------------------------------------

.. figure:: ../reference/images/c5-turns.png
   :class: plate
   :alt: Two fans carry a wall around a turn. In the third section finite quadrilaterals fill the material behind the blind floor.

   Follow the green fan around each turn. The wall is smooth, but two
   branches of the sketch meet there. Continuing a strip between the
   branches to their meeting point would give it zero width.

The :doc:`crossing constructor <construction>` turns the strips around
that point instead. Behind the blind floor it adds full cells to cover
the material. A :doc:`straight sweep <../reference/certified-sweeps>`
uses a collar and a core below a blind floor. Both constructions spend
cells where a simpler layout would pinch. The number of saved parents
alone says nothing about the quality of the resulting coordinates.

Now compare the three things one can change:

#. **Edit the radius.** Move the centre along the bisector, move the
   inner junction and redistribute the longitudinal intervals. Check
   the same oriented neighbours, coverage and regularity again. In the
   :doc:`worked edit <../tutorials/crossing>`, the radius falls from 2
   to 0.51 mm. The reported upper bound on the ratio is about 49.84,
   not a sampled maximum. A failed proof leaves the prior revision in
   place. It does not authorise an automatic change of topology.
#. **Tighten a proof.** Bound the derivatives on smaller parameter boxes
   to decide whether the same cell passes. No knot, neighbour or
   displacement coefficient needs to change.
#. **Refine the displacement.** Add functions where the solution needs
   them. This changes neither the saved geometry nor its certificate.
   A finer field cannot repair a folded cell. A well-shaped cell cannot
   guarantee that the stress is resolved. A sharp re-entrant corner, for
   example, can concentrate stress without any cell collapsing. A
   singularity of the **solution** is not a singularity of the **map**.

Continue with :doc:`round-and-reuse` to see which cells move. For the
mathematical argument, see :ref:`regular-span-certificate`.
