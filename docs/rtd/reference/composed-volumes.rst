Composed volumes and shape preservation
========================================

Slide a part across a table. Its hole moves, but a gauge pin still fits.
Stretch the part sideways and the hole may become oval. Both operations can
leave **every stored NURBS control point untouched**. How?

The kernel keeps the original part and a separate rule for moving points.
It evaluates the part first, then applies the rule to the position it gets.
Applying one function to the result of another is called **composition**.
The solver sees the resulting shape. The original remains available.

.. note::

   Experimental Rust API only. There is no saved operation, SolidCraft
   command or STEP conversion for this view yet.

One address, two maps
---------------------

.. figure:: composition-map.svg
   :class: atlas
   :alt: A dot on the middle grid line follows a curved section and a sideways bend shared by both halves.

   Follow the orange dot from left to right. The orange line is the join
   between two parents seen in section. The grid samples the maps.
   Its lines do not add CAD edges.

1. **Find the point.** A parent and three local parameters ξ identify
   a material point. Its native NURBS map G gives the physical position
   **x = G(ξ)** in millimetres.
2. **Move the point.** An envelope is a box with a grid of displacement
   controls. Bernstein polynomials blend these into a smooth displacement
   d throughout the box. The new position is **H(x) = x + d(x)**.
3. **Combine the steps.** The new map is **F(ξ) = H(G(ξ))**.
   A second envelope acts at the position returned by the first. Order
   matters. Scaling 4 mm by 1.25 then adding 1 mm gives 6 mm.
   Adding first and scaling afterwards gives 6.25 mm.

At a join, two parents may use different local addresses for the same
physical point. If both give x, both return H(x). A shared envelope
therefore keeps a watertight join watertight even at a partial interface.
An existing gap cannot be closed by a one-to-one map. See :doc:`exact-interfaces`.

For a nonlinear H, moving only the NURBS control points and evaluating the
original basis generally gives a different curve. The implementation
evaluates H **at the physical point**. It does not fit a new NURBS net.

What does “preserve” mean?
--------------------------

.. figure:: composition-metric.svg
   :class: atlas
   :alt: A circle stays circular under rigid motion and scaling, becomes an ellipse under unequal stretch and bends under a nonlinear map.

   Four examples starting from the same circle. Orange markers follow
   two material points. Dark segments connect them to the transported
   centre and their opposite points.

**Keeping the source** means the view borrows the original body. Discarding
the view recovers the source without an inverse calculation. **Keeping the
shape** means distances between material points remain unchanged. Even a
rigid translation preserves shape while changing coordinates. **Keeping
a datum fixed** means every point on it stays at its original coordinates.

For affine envelopes the kernel checks that all control differences along
each direction are constant, then computes the matrix A of the linear
part and its Gram matrix AᵀA in exact rational arithmetic.

.. list-table:: What the metric classification guarantees
   :header-rows: 1

   * - Classification
     - Test
     - Consequence for a radius R
   * - Rigid
     - AᵀA = I
     - All lengths stay unchanged.
   * - Similarity
     - AᵀA = s²I for s positive
     - A circle stays circular with radius sR.
   * - Other affine
     - Constant A, unequal stretch
     - A circle may become an ellipse. Its plane matters.
   * - Free form
     - Derivative varies with position
     - No global radius guarantee.

Call **ComposedBody::require_rigid()** when dimensions must survive
every layer. This optional check rejects even a uniform scale and two
non-rigid layers that happen to cancel. It refuses incompatible requests.
It does not restore a distorted radius.

A real fillet inside a fixed box
--------------------------------

The regression test replays a blind pocket with a rounded opening, five
native parents and thirteen analysis cells. On a 10 × 10 × 8 mm stock,
let x, y and z denote numerical coordinates in millimetres. Move points
only along x by the following amount in millimetres.

.. centered:: Δx = 0.000001 × x(10 − x) × y(10 − y) × z(8 − z)

On any of the six stock planes one factor vanishes. Every point on those
planes stays fixed. The lip turns down into the pocket and leaves the top
plane. Its points then move by different amounts.

.. figure:: composition-lip.svg
   :class: atlas
   :alt: A on the wall, B on the arc and C on top move right by 0.5168, 0.1037 and zero micrometres respectively.

   The original arc uses equal horizontal and vertical scales. The bars
   measure displacement separately. The section stays in the same plane
   because y does not change.

.. list-table:: Three points from the same native span at y = 5 mm
   :header-rows: 1

   * - Point
     - Original (x, z) in mm
     - New x in mm
   * - A · wall
     - (7, 7.875)
     - 7.000516797
   * - B · arc
     - (7.05, 7.975)
     - 7.050103663
   * - C · top
     - (7.125, 8)
     - 7.125000000

The unique circle through A, B and C has radius **0.125000 mm before**
and **0.124382 mm after**. That rules out the original circular profile
at its specified radius. Three points alone cannot show that the
transported curve is circular, or give its local radius of curvature.
The displayed coordinates are rounded. The test uses full precision.

If the stock must change **and** the fillet must retain its radius,
a global rigid check is too restrictive. A future operator could leave
a whole neighbourhood of the lip rigid, or reconstruct the fillet from
its new supporting surfaces. Neither local strategy is implemented.
A single polynomial displacement that vanishes throughout an open
subvolume vanishes everywhere in its box. A local freeze would therefore
need a different construction, for example joined pieces.

Why the part cannot fold over itself
-------------------------------------

For each box direction of length L and degree p (one to three), compare
each neighbouring pair of displacement controls. Multiply the sum of
absolute component differences by p. The result must be strictly below L.
The kernel uses integer nanometres for this comparison and checks that
the incoming shape fits inside each box using conservative bounds.

Bernstein derivative bounds then give a maximum relative displacement
variation q below one. For any two points x and y in the box, using
the sum of absolute components as the norm,

.. centered:: (1 − q) ‖x − y‖₁ ≤ ‖H(x) − H(y)‖₁ ≤ (1 + q) ‖x − y‖₁.

The positive lower bound keeps distinct points apart. The upper bound
limits stretching. Neither requires unchanged distances. This sufficient
test can reject a perfectly valid large rotation. A refusal alone does
not prove a fold.

What the mechanical solver integrates
--------------------------------------

A tangent vector from G is multiplied by the derivative of H at G(ξ).
The outer derivative is invertible, so it preserves rank. A singular
contact rail remains singular. The :doc:`singular-maps` rules still matter.

The Rust entry point **mechanical_job::solve_composed_body** uses the
transported tangents for physical gradients and loaded areas. It keeps
the polynomial Q2 field at h0 with C⁰ joins and automatic Gauss/Duffy
quadrature. The envelope changes the unloaded design before solving.
Elastic displacement is measured from that new shape. Equal basis counts
do not imply equal stiffness or equal numerical accuracy.

Face identities travel with the source. Traction vectors stay in world
axes. A coordinate-plane filter requires that coordinate to be preserved
by every layer, even when one particular plane happens to stay fixed.
Keep the view with the result. Plotting its coefficients on the original
body alone would show the wrong geometry.

Reproduce the check
-------------------

.. code-block:: console

   $ cargo test --profile iter --locked --test composed_volume anchored_warp -- --nocapture

The line beginning “three-point section radius” reports both radii.
The `capability contract <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/composed-volumes.md>`_
lists the inverse shear and independently transformed control tests.
The distinction between shape control and field support follows
`Guerder, chapter 4, pp. 84–90 <https://theses.hal.science/tel-03859679/document#page=85>`_.
