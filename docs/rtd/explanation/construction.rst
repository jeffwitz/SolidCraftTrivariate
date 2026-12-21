How two sketches become one curved solid
========================================

Look through the hole from above. Light passes all the way through. Now
look into the opening on the side. Part of the wall is missing where the
holes meet, but you can still see the floor at the back. How can we fill
**only the material** with regular curved bricks, including at the ends of
those gaps?

.. figure:: ../reference/images/c5-native.png
   :class: plate
   :alt: Curved hexahedra on the outside of the stock and a second view showing the through wall, blind wall, floor, round and bevel.

   **1 · Read the solid from both sides.** The right view hides the
   stock to reveal the surviving cut surfaces. The floor is at the far
   end of the blind cut, mostly hidden from this direction.
   The round belongs to the outside of the stock, the bevel to the entrance.
   Lines on a wall are cell edges, not extra sketch entities.

This example, **C5**, uses two closed cubic contours on perpendicular
planes. Each is swept in a straight line. The crossing, the upper round
and the lateral bevel must be present in the **same final solid**. In the
shared construction, a change to an earlier operation replays the whole
definition. A successful solve of a simpler prefix would load a different
part.

Read the history before choosing a partition
---------------------------------------------

.. figure:: ../reference/images/c5-sketch.png
   :class: plate
   :alt: Cubic controls in the x-y and x-z planes, bands at four projection reversals and a section through both openings before edge treatments.

   **2 · Pick an x station.** Read the two corresponding intervals in the
   sketches. In a section normal to x, the first removes a strip through
   the height. The second removes a strip only as far as the blind floor.
   Their overlap is void once, not twice. The narrow shaded bands mark
   the turning regions explained below.

Use local axes. The through sketch lies in the x–y plane and is extruded
along z. The blind profile lies in x–z and cuts from low y towards the
back. Call its stopping coordinate the floor, even though that surface is
vertical on screen. For a point to be material it must be in the stock,
outside the through column, and either outside the lateral column or
behind its floor. Next account for the two edge treatments.

This test is more informative than a list of faces. It tells us which
side of an intersection to keep, where material returns, and which of
the final surfaces belongs to which operation.
At the blind floor, a free wall can end and a contact between two
pieces of material can begin. Resolve those transitions in one section
plan so the neighbours on both sides use the same contact region.

Follow a brick to a turning point
----------------------------------

**Away from a turn** put stations at the ends of the intervals where
the two profiles have an unambiguous order. Between consecutive stations
``a`` and ``b``, combine an interval in y and one in z. Omit the pairs
that fall in the openings. The retained brick maps the unit cube by::

   x = a + (b − a) u
   y = y₀(x) + v Δy(x)
   z = z₀(x) + w Δz(x)
   det J = (b − a) Δy(x) Δz(x)

Think of sliding a section from left to right. At the leftmost point of
a loop, the two branches meet. Continuing the same formula through the
turn would squeeze a row to zero width. Adding more stations close to the
turn would still leave a collapsed end.

.. figure:: ../reference/images/c5-turns.png
   :class: plate
   :alt: Details of the through fan and lateral fan. A dashed boundary meets ordinary lanes. In the third panel additional tiles fill the blind core.

   **3 · Change coordinates, not the wall.** Follow the outside chain into
   the fan. Compare B and C: the outline of the side opening is identical
   but the empty region in B has become a filled plug behind the floor in C.

**At the turn** keep the curve's own parameter. Four quadrilaterals join
its split edge to a rectangular chain. Each planar tile has coordinates
``Q(u,v) = (X,Y)``. Lift it through a regular interval of the other sketch:
``z = z₀(X) + w Δz(X)``. Now ``det J = Δz(X) det DQ``. The fan has no zero-width end. For the other profile exchange the
roles of y and z and restore orientation. This is why the four turn bands
must be separated. Two simultaneous turns are not covered by this argument.
Shear still matters even with a positive determinant.

Finish two different edges
---------------------------

.. figure:: ../reference/images/c5-edges.png
   :class: plate
   :alt: Three quadrilateral sectors in a quarter disk, a miter between perpendicular rim sweeps and the normal section of the equal-setback bevel.

   **4 · Read the contacts.** The meridian shows the actual round section.
   The miter and the normal section of the bevel are explanatory sketches.
   A setback measured along a normal is not a scaling about a convenient
   centre.

* **Round.** Split the quarter disk into two arc sectors and a core. Sweep
  these three quads along each rim to the diagonal miter. Matching contacts
  on both incident walls keep the circular cylinders exact on the quantized
  design. Change the radius with the :doc:`neighbourhood <round-and-reuse>`.
* **Bevel.** Move the entrance along the normal of the original lateral
  sketch and taper that displacement to zero over the same axial setback.
  A cubic curve need not have a rational unit normal. Certify the wall and
  the offset against the source, including joins, rather than calling the
  whole result exact. The entrance layer must clear the intersection.

A graph of a cubic over x need not itself be polynomial. Even before
beveling, the constructor checks the graph approximation against the
original restricted curve over its **whole interval**. The cumulative
support error must fit the approximation allowance. Exact extraction
later reproduces that certified geometry; it cannot erase its design error.

Check the material, then save the parents
------------------------------------------

1. **Geometric validity.** Check the ordered sections, floor, contact
   loops, support identities and closure. Opposite traces cancel on
   paired faces. The specified exterior has winding one in material and
   zero outside. Positive local orientations then give one preimage in
   material away from the faces. Identify the common traces by incidence.
   A volume sum alone could hide a gap and an overlap of equal size.
2. **Map regularity.** Positive weights, derivative enclosures from rational
   Bernstein controls and subdivision must prove positive determinant and
   a spectral condition number at most 50 on **each closed unit cube**. A proof
   split changes neither the brick count nor the field. A cell pinched
   at a single corner would fail the closed-cube test.
3. **Storage.** Pack compatible complete neighbours into clamped NURBS
   parents. Keep partial contacts between parents. Re-extract each span,
   normalize the common homogeneous scale and compare the entire net,
   orientations and boundary owners. The nominal example stores **64
   parents**; its **6,574 hexes** are restrictions of those parents.
4. **Analysis admissibility.** Still check the chosen field, integration,
   constraints and loads. A viewer uses the oriented exposed restrictions;
   the :doc:`fitted field <fitted-thb>` uses the volume restrictions.
   Neither uses a second fit of the skin.

.. figure:: ../reference/images/c5-extraction.png
   :class: plate
   :alt: The two cut walls, with parent and design boundaries at left, and with every extracted span edge at right.

   **5 · Read one saved revision twice.** On the left, follow a parent
   up the through wall. On the right count the fine edges inside it.
   Both views use the same control nets and camera. Hiding internal
   span edges does not remove a surface or move the red intersection.

The exterior and the two cut-wall views come from the :doc:`shared
revision <../reference/shared-volume>`. The intervening section drawings
explain the geometric construction; they are not meshes for analysis.
Next, check :doc:`whether the cells keep their shape <regular-maps>`
as the radius decreases. To reproduce the edit, run :doc:`../tutorials/crossing`.
