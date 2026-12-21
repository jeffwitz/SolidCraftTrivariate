How the field refines without changing the solid
================================================

Imagine cutting the solid open **after** the solve. The CAD boundary
has not changed. The field near the cut wall contains many more pieces
than the field far from it. What did we subdivide?

A macro is one curved hexahedron obtained by exact knot-span extraction
from a :doc:`saved parent <construction>`. Its map takes a unit cube into
the material. To integrate the stiffness we use the map's determinant for
volume and its inverse transpose to turn reference gradients into physical
gradients. Surface loads need the actual area factor of the selected face.
None of these operations replaces the map by a 27-point approximation.

Where do the unknowns live?
-----------------------------

Place a quadratic spline space on each macro. Match common traces in
oriented face coordinates, not by nearest control point. An edge, vertex
or face shared by several macros uses the lowest incident level. Compare
the traces at common fine resolution. Finer neighbours do not get free
hanging coefficients along that join.

.. figure:: ../reference/images/c5-thb.png
   :class: plate
   :alt: A coarse basis function loses the contributions covered by fine functions. A logarithmic graph compares local and uniform numbers of free components.

   **6 · Truncation.** On the left, knot insertion expresses a coarse
   function in fine functions. Remove only the descendants whose entire
   supports the finer region takes over. On the right, the uniform fine
   counts are estimates of dimension, not timings or solved systems.

This is a **truncated hierarchical B-spline** (THB) field. The simple
internal knots give C¹ inside a macro. Across macro interfaces the
contract is **C⁰ displacement**, not continuous physical gradients. Stress
uses derivatives and can jump. For a different use of C¹ see the
:doc:`compatible axial runs of a straight sweep <../reference/certified-sweeps>`.
A physical grid can also be hierarchical, so “THB” alone does not tell
you whether a calculation was fitted or immersed.

Why correct the quadratic field?
---------------------------------

Stretch the part uniformly. A linear displacement in the world ought to be
representable. But on a curved macro with map F, a physical affine field
``b + A x`` becomes ``b + A F``. F can be rational and of much higher
degree than two. A bare polynomial Q2 space can fail this simple test.

Interpolate the map at the 27 quadratic nodes, calling that interpolant
I₂F. Fit a gradient to incident edge differences at each vertex. Blend
those gradients over the brick and apply them to **F − I₂F** as a
correction to the displacement. For the affine example, the fitted
gradient is A, so the correction restores exactly the missing term.
The fit needs independent edge directions; the base uses a separate
tangential fit to preserve the clamp. Shared vertex data and matching
traces preserve conformity. The correction introduces no new unknowns,
but it does introduce :doc:`neighbour dependencies <round-and-reuse>`.

Follow the loaded part
-----------------------

Clamp the whole start cap. Apply a constant downward traction on the
**remaining flat top**, not the fillet, hole, bevel or blind floor. For
each requested study the fitted worker constructs the space and checks
support, affine reproduction, continuity and equilibrium. Refinement is
local; equilibrium is solved globally.

.. list-table:: Meaning of the highest requested level in the linked profile
   :header-rows: 1
   :widths: 15 45 40

   * - Level
     - Selection
     - What it does not mean
   * - L0
     - One field interval per direction on every macro
     - One basis function per parent
   * - L1
     - Refine at cut walls, floor and bevel
     - One uniform split of the stock
   * - L2
     - Rank eligible regions by interior traction imbalance from this study's L1, Gauss 4 solve
     - A certified stress error estimate
   * - L3
     - Add turning wall regions and grade neighbouring levels
     - Refine by looking at reference FEM peaks

.. figure:: ../reference/images/c5-walls.png
   :class: plate
   :alt: Local refinement levels on the two cut walls, then one-sided von Mises stresses on the same undeformed walls.

   **7 · Locate a stress sample.** Stock is hidden in both views. The
   left shows field spans. The right samples each face separately and
   saturates at **8 MPa**. The colours do not bound wall stresses.

In the nominal pressure L3 example, 5,442 macros stay at level zero;
896, 188 and 48 reach levels one, two and three respectively. Add these
numbers to recover **6,574 macros**. Weight them by 1, 8, 64 and 512
instead and obtain **49,218 integration spans**. Neither count is the
**375,660 free displacement components** after sharing traces and fixing
the base. The model still has **64 parents**.

When a good global check hides a local failure
-----------------------------------------------

.. figure:: ../reference/images/c5-comparison.png
   :class: plate
   :alt: Differences on eight physical stress profiles and two nearly equal peaks whose ranking changes on one line.

   **8 · Keep the failed tests visible.** Compare like physical locations.
   P4 and P5 name two tetrahedral FEM resolutions, not polynomial orders.
   On the line with two competing peaks, a small change in amplitude
   switches which end contains the largest sample.

A balanced reaction checks the resultant. A small residual checks the
discrete equations. Neither locates a stress concentration. In the
`archived pressure comparison <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/recipe-turn-thb.md>`_,
the B peak at 0.5 mm missed the P5 station by **0.204 mm**, outside
the **0.15 mm** gate. The equal-dimension comparison also failed. Even
L0 had more free components than the immersed controls. Neither faster
assembly nor a better pressure peak follows from sharing the geometry.

Different experiment: prescribe travel
----------------------------------------

.. figure:: ../../../article/Figure/09-travel.png
   :class: plate
   :alt: Normal displacement under pressure, prescribed motion over the full top, selected partial mask, then motion under the partial constraint.

   **9 · Selection is not displacement.** The third view marks the selected
   patch. The fourth shows the computed motion. White is missing material,
   not a clamped zone. Tangential motion is free on the selected plateau.

A uniform pressure generally produces a nonuniform displacement. Prescribing
its **mean** at every point makes a different problem. Remove pressure,
keep the base fixed and prescribe only normal travel. The unselected
part in the partial experiment must remain free. The earlier pressure
solution is no longer an appropriate stress reference.

.. figure:: ../../../article/Figure/10-travel-profiles.png
   :class: plate
   :alt: Same-travel comparisons on four sampling lines and a detail of stresses near the FEM maximum on line B.

   **10 · Hold the physical condition fixed.** Use the same-travel FEM
   solution for the full plateau. The separate L0 partial mask only tests
   selection and release, not FEM accuracy.

This `travel study <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/recipe-dirichlet.md>`_
is an offline control, **not an option** in the linked traction-only form.
Figures 6–10 are from the :download:`manuscript <../../../article/article.pdf>`;
they are not regenerated by opening a study. Continue with
:doc:`../tutorials/shared-study` or :doc:`immersion`.
