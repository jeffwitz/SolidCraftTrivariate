How the field refines without changing the solid
================================================

Return to the **original 2 mm fillet**. This time, keep the solid fixed
and ask for more detail in the stress near the openings. The CAD boundary
has not changed, but new lines appear on the cut walls. What did we
subdivide?

A macro is one curved hexahedron obtained by exact knot-span extraction
from a :doc:`saved parent <construction>`. Its map takes a unit cube into
the material. To integrate the stiffness we use the map's determinant for
volume and the Jacobian’s inverse transpose to turn reference gradients
into physical gradients. Surface loads need the actual area factor of the selected face.
None of these operations replaces the map by a 27-point approximation.

Where do the unknowns live?
-----------------------------

Place a quadratic spline space on each macro. Match common traces in
oriented face coordinates, not by nearest control point. An edge, vertex
or face shared by several macros uses the lowest incident level. Compare
the traces at common fine resolution. Finer neighbours do not get free
hanging coefficients along that join.

Consider a coarse basis function whose support straddles the boundary
of the refined region. Knot insertion expresses it as a sum of finer
functions. Remove from this expansion only those descendants whose
entire support the fine region has taken over. The truncated coarse
function still participates on the coarse side; the new fine functions
supply independent coefficients inside. This is different from giving
every fine cell its own independent quadratic displacement.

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
     - Split all parents or refine every wall uniformly

.. figure:: ../reference/images/c5-pressure-l0.png
   :class: plate
   :alt: L0 field spans on the openings and one-sided wall stresses for the clamped pressure lesson.

   **6 · Start at L0.** The :doc:`tutorial <../tutorials/shared-study>`
   uses Gauss order 4 and 168,765 free displacement components. Each
   visible quadrilateral on the left is a macro face. Follow the lip
   of the blind opening and the ends of the through opening.

.. figure:: ../reference/images/c5-pressure-l3.png
   :class: plate
   :alt: Graded field levels L0 through L3 on the cut walls and one-sided stresses at the same camera angle as L0.

   **7 · Locate a refinement.** Same geometry, clamp, material and load;
   L3 uses Gauss order 6. The dark areas on the **left** resolve short
   field spans; they do not represent stress. On the **right** the two
   studies use the same scale, saturated at 8 MPa. Samples come from
   inside each macro, without averaging across the joins.

In the nominal pressure L3 example, 5,442 macros stay at level zero;
896, 188 and 48 reach levels one, two and three respectively. Add these
numbers to recover **6,574 macros**. Weight them by 1, 8, 64 and 512
instead and obtain **49,218 integration spans**. Neither count is the
**375,660 free displacement components** after sharing traces and fixing
the base. The model still has **64 parents**.

What can we infer from the two pictures?
-------------------------------------------

The first thing to compare is **the position of the walls**. Refining
can add lines in the left panel without changing a silhouette. Then
compare stresses at the **same material point**, using the same side of
a join. The two examples also differ in quadrature; they do not isolate
the error due to refinement. For that experiment fix the integration
order first and separately check sensitivity to quadrature.

A balanced reaction checks the resultant. A small residual checks the
discrete equations. Neither locates a stress concentration. In particular,
a red strip can contain several peaks above the display limit. These
pictures do **not** qualify peak placement, convergence or performance.
Use :doc:`the verification checklist <../reference/cad-to-iga>` and
keep the sampled tensors, coordinates, side and units for any comparison.

Continue with :doc:`../how-to/check-field-contract` to inspect a result
or see :doc:`immersion` for a field that does not use macro coordinates.
