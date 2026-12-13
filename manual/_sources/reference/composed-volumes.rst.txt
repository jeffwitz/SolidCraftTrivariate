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

   The composed view is an experimental Rust API. There is no saved operation, SolidCraft
   command or STEP conversion for this view yet.

For an existing design dimension, jump to `Changing a fillet radius by construction`_.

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
its new supporting surfaces. Neither local strategy is implemented in the envelope API.
A single polynomial displacement that vanishes throughout an open
subvolume vanishes everywhere in its box. A local freeze would therefore
need a different construction, for example joined pieces.

Changing a fillet radius by construction
----------------------------------------

Suppose the drawing asks for a larger opening fillet while keeping the
bore diameter and stock height. **Edit the radius in the native feature.**
The construction already knows which two surfaces must be tangent.
A free deformation has no such information.

.. figure:: composition-radius.svg
   :class: atlas
   :alt: Doubling the radius shifts the wall contact down and the top contact outward. The area between the quarter circles is removed.

   Illustrative design edit. Green is the original lip and orange the new
   one. The thin grey lines extend the supports to their theoretical sharp
   corner. The grid on the right sweeps intermediate radii and angles.
   It shows removed material, not the solver's integration cells.

The wall and top **stay on the same cylinder and plane**. Their trimmed
extents change. The wall ends lower down and the flat top starts farther
from the axis. Freezing every point of the old faces, including their
contact circles, would prevent this edit.

Derive the new surface
~~~~~~~~~~~~~~~~~~~~~~

Take a vertical pocket centred on the z axis. Let R be its bore radius,
h the top elevation, ρ the distance from the axis and r the fillet radius.
In section, the centre of the tangent circle must be r away from both
supports. On the material side this places it at (R + r, h − r).
Starting on the wall at θ = 0 and finishing on the top at θ = π/2 gives

.. math::

   \rho = R+r(1-\cos\theta), \qquad z=h+r(\sin\theta-1).

Rotate this section through azimuth φ to obtain the surface point

.. math::

   X_r(\theta,\varphi)=(\rho\cos\varphi,\ \rho\sin\varphi,\ z).

Two checks explain why the construction works for any positive radius
that fits the neighbouring geometry.

* Subtract the centre. The squared distance is
  :math:`r^2(\cos^2\theta+\sin^2\theta)=r^2` everywhere on the arc.
* The section tangent is :math:`r(\sin\theta,\cos\theta)`.
  It is vertical at the wall and horizontal at the top.

These trigonometric expressions describe the shape. For a rational
quadratic representation of a quadrant, use the half-angle parameter
:math:`t=\tan(\theta/2)` between zero and one.

.. math::

   \cos\theta=\frac{1-t^2}{1+t^2},\qquad
   \sin\theta=\frac{2t}{1+t^2}.

The same substitution works by quadrant around the bore. This gives
rational charts for the ideal lip with rational dimensions. Uniform
increments of t do not correspond to uniform angles.

What the arrows actually measure
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Keeping both angles fixed and subtracting the two surface positions
gives an exact finite change, with no small-step approximation.

.. math::

   X_{r_1}-X_{r_0}=(r_1-r_0)
   \begin{pmatrix}
   (1-\cos\theta)\cos\varphi\\
   (1-\cos\theta)\sin\varphi\\
   \sin\theta-1
   \end{pmatrix}.

In the figure the radius increases by 0.125 mm. The wall contact moves
down by 0.125 mm, the top contact moves out by 0.125 mm, and the point
at 45° moves about 0.0366 mm in each of those directions. Dividing by
the radius increment gives the surface sensitivity to r at fixed angles.

**This is a correspondence between two designs.** A machining operation
removes the shaded band. The arrows do not track particles of removed
material or predict elastic displacement.

From a surface to a volume
~~~~~~~~~~~~~~~~~~~~~~~~~~~

If the two designs share a compatible volume chart G with the same
parameter addresses ξ, the corresponding change inside that chart is

.. math::

   \Delta G(\xi)=G(\xi;r_1)-G(\xi;r_0).

Where the original chart is invertible, the physical transformation is
:math:`G_{r_1}\circ G_{r_0}^{-1}`. Evaluating both maps at ξ avoids that
inverse. If several addresses represent one physical point, they must
still agree after the edit. This includes shared interfaces and collapsed
boundaries. A rebuild that changes the partition can invalidate this
pairing. Matching array indices is insufficient.

The surface formula leaves the interior extension undetermined.
A valid construction must also fit the available wall depth and top
clearance, join neighbouring volumes without gaps or overlaps and check
orientation and any singular sets. See :doc:`singular-maps`.

Which operation should I use?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* **Known native radius.** For supported pocket histories, publish the
  driving dimensions, edit the cap fillet radius in **Change Parameters**
  and refresh. The kernel replays the operation and checks the new body.
  A failed replay leaves the previous body in place. See the
  `driving dimensions contract <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/solidcraft-driving-dimensions.md>`_.
* **Keep all dimensions.** Require rigid layers on the composed view.
* **Change the surrounding stock while keeping a local radius.** Replay
  the feature on compatible new supports where available. General local
  constraints inside a free envelope remain open. An imported surface
  alone does not establish a driving dimension or its design intent.

Using the revision transport in Rust
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For compatible cap edits, **RevisionTransport** now pairs the two actual
native bodies. Supply the original feature, its contour identifier, the
cap side, a replacement of the same kind and a cell budget per revision.

.. code-block:: rust

   use solidcraft_trivariate::revision_transport::RevisionTransport;

   let change = RevisionTransport::replace_cap(
       &feature, contour, upper, new_operation, budget,
   )?;
   for cell in change.cells() {
       let sample = cell.evaluate([0.5, 0.5, 0.5])?;
       let shift_mm = sample.difference.position;
       let local_derivatives = sample.difference.jacobian_columns;
   }
   let revised_feature = change.into_target();

In the pocket example the lowest parameter of the lip moves from
63/64 to 31/32. A point at 63/64 used to be at the wall contact.
Keeping that number in the second design would put it halfway along
the new parameter interval. Instead, the start of the first interval
maps to the start of the second, and the midpoint to the midpoint.

The code checks the ordered cuts, oriented interfaces, face identities
and singular locations before returning paired cells. It evaluates
the two rational maps in local coordinates without a physical inverse.
Use the revised body for a new solve. The original remains unchanged.

When the partition changes
~~~~~~~~~~~~~~~~~~~~~~~~~~

Imagine that a larger fillet makes one of the original volume maps fold.
The editor may find a better cut. Even if both parts have the same number
of parents, the third parent in one can now cover a different region in
the other. Comparing points by their old parent number would be unsafe.

For supported section rebuilds the kernel tries a different route.

1. Take a cutting plan recorded by either revision.
2. Construct both shapes from their definitions on that plan, each with
   its own radius. Certify the maps again for each shape.
3. Pair these temporary cells and evaluate the change there. Retain the
   actual native revisions for editing and simulation.

Inspect **change.common_variant()** to see whether a temporary plan was
needed. Resolve cell addresses in **change.charts()**. An identical name
in a saved part need not denote the same volume. The temporary charts
are discarded when the revised feature is taken.

A shared plan must work for both shapes. The fallback covers complete
section contours with plan-independent offsets. It can refuse an edit
even when each endpoint separately is valid. For instance, fitting a
spline offset on different intervals could change the surface. Opening
a new through hole also changes the topology of the material itself.
A continuous invertible map of the entire solid cannot do that.

Only the two endpoints are checked.
The API does not certify intermediate shapes or expose a general
derivative with respect to the radius. See the
`revision transport contract <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/revision-transport.md>`_.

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
