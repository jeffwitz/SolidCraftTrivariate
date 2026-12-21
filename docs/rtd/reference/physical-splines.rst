Immersed splines on a physical grid
====================================

Use this reference for ``physical_q2_c1``. A quadrature point starts
in a native volume. Its physical position selects the **grid** functions
that contribute to the stiffness. Grid refinement does not split a CAD
parent. See :doc:`../explanation/immersion` for what a B-rep would need
to provide instead, and :doc:`../how-to/refine-physical` for a native
pocket example. For a fitted solve use :doc:`cad-to-iga`.

.. contents:: In this reference
   :local:
   :depth: 2

1. Put the displacement basis in physical space
------------------------------------------------

A change of unknowns
~~~~~~~~~~~~~~~~~~~~~

Suppose a single smooth function is defined on a box containing the
solid. Restrict its values to material. On either side of any artificial
join the two chart expressions are compositions of the **same** function
with different maps. With :math:`x=X(\xi)`,

.. math::

   \widehat u(\xi)=U(X(\xi)),\qquad
   D_\xi\widehat u=(D_x U)(X(\xi))\,J(\xi).

A fitted implementation would multiply by the inverse of J to recover
the physical derivative. Here :math:`D_x U` is available directly,
including at a point with several parameter preimages. We never perform
the potentially unstable multiply-then-invert operation. At a collapsed
edge there is one position, hence one displacement. For bounded material
and bounded spline derivatives this restriction has finite elastic energy.

The resulting method is an **immersed spline space with geometry-fitted
integration**. Only the unknowns are immersed. The domain still comes
from the rational volumes. This differs both from meshing the exterior
with flat facets and from using each NURBS control point as an unknown.
The motivation for separating geometry and approximation is shared with
`geometry-independent field approximation <https://arxiv.org/abs/1706.06371>`_.
Here we go further by defining the basis in ambient physical coordinates.

Construct the basis
~~~~~~~~~~~~~~~~~~~~

Let R be an orthonormal, right-handed frame with its last vector pointing
into material from the support plane. Choose an in-plane tangent for the
first vector and form the second by cross product. Project the dehomogenized
control points onto this frame. Positive weights give a containing box.
Its origin is o and its grid pitches are :math:`h_j`. The grid coordinates
are :math:`y=\mathrm{diag}(1/h_j)R^T(x-o)`. Separate an integer cell
index from the local fraction :math:`t\in[0,1]` along each axis.

The three active uniform quadratic factors are

.. math::

   b_0(t)=\tfrac12(1-t)^2,\quad
   b_1(t)=\tfrac12+t-t^2,\quad b_2(t)=\tfrac12 t^2.

Their sum is one. Their derivatives are :math:`t-1,1-2t,t`. At the
right endpoint the values are :math:`(0,1/2,1/2)` and the slopes are
:math:`(0,-1,1)`. Shift the coefficient indices by one on the next
interval. Its left endpoint values and slopes give identical combinations
of the same global coefficients. This proves C¹ across simple grid knots.
Second derivatives may jump. Within each grid cell the functions are
polynomials, even where an unrelated CAD interface crosses the cell.

.. figure:: ../_static/atlas/grid-basis.svg
   :class: atlas
   :alt: A quadratic cardinal spline over three intervals with its continuous piecewise linear derivative. Three strong indices extend a fourth coefficient near a cut.

   One global spline consists of three pieces. Orange dots in the first
   two panels mark the same internal knots. The right-hand panel illustrates
   extension of coefficients in index space.

Tensor products give 27 active scalar functions per Cartesian cell. To
differentiate a product, differentiate one factor, divide by the pitch
in that direction and rotate into physical coordinates. With scalar
functions :math:`B_i` and global vector coefficients :math:`c_i`,

.. math::

   U(x)=\sum_i B_i(y(x))c_i,\qquad
   \nabla_x B_i=R\,\mathrm{diag}(1/h_j)\nabla_y B_i.

The full space reproduces tensor quadratics, including translations,
rotations and constant-strain fields. Simple knots and one homogeneous
elasticity tensor give continuous stress throughout the represented
material. No penalty, interface post-processing or choice of a more
favourable side is involved. A homogeneous solution can still be wrong
on both sides by the same amount.

2. The price of immersion
---------------------------

Small supports and polynomial extension
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A basis function whose support barely touches the part has very little
energy. Several such functions may also look nearly dependent on the
remaining sliver. Diagonal rescaling addresses small norms but cannot
separate near-parallel vectors. See the review by
`de Prenter et al. <https://arxiv.org/abs/2208.08538>`_.

Use the nonnegative basis to estimate the material share of each support,

.. math::

   \rho_i=\frac{\int_{\Omega} B_i\,dV}{\int_{\mathrm{box}} B_i\,dV}.

The denominator accounts for truncation at the outer box. This is a
weighted support fraction, distinct from the filled volume of one cell.
In the worked implementation the cutoff is 1%. Strong coefficients
remain independent before clamping. In the sampled material and a
one-cell halo, express weak coefficients through nearby complete
:math:`3\times3\times3` strong stencils. Reject an unresolved region
without an admissible stencil. This reduces the space **before** solution.

Why this can preserve useful modes is easiest to see on the unit line.
The cardinal coefficients of :math:`x^2` in the indexing above are
:math:`(i-1/2)^2-1/4`, as direct substitution in one cell verifies.
They are quadratic in the index. The third difference vanishes, so
:math:`c_3=c_0-3c_1+3c_2`. Apply the corresponding Lagrange weights
in each direction. Every complete donor stencil reconstructs the same
quadratic sequence. A weighted combination with weights summing to
one keeps that property.

For this realization use all nearest complete stencils within four
grid steps. Weight a stencil by its centre support fraction squared
divided by the squared norm of its extrapolation row, then normalize.
This reduces sensitivity to how equidistant donors were enumerated.
It is an engineering variant of the extension principle described by
`Burman, Hansbo, Larson and Larsson <https://arxiv.org/abs/2205.06543>`_.
Their stability results cannot be transferred automatically to this
distance rule, threshold or quadrature estimate.

Clamping and reduction
~~~~~~~~~~~~~~~~~~~~~~~

At the base of a uniform cardinal grid the first two factors equal
one half. Setting their two coefficients to opposite values gives
zero trace. Apply this relation for every in-plane index and vector
component, including extended rows. Setting the first layer alone to
zero leaves half of the second layer in the trace. Setting both to zero
would also prescribe a derivative.

Collect extension and constraints in P, so that the full coefficient
vector is :math:`d=Pz`. For zero prescribed displacement the reduced
system and check are

.. math::

   P^T K P z=P^T f,\qquad
   \eta=\frac{\|P^T(KPz-f)\|_2}{\|P^Tf\|_2}.

The full residual contains support reactions and constraint forces.
Test equilibrium against admissible variations. Check the resultant
separately. A small projected residual demonstrates an accurate solution
of this algebraic problem, not an accurate continuum stress.

Where the construction is appropriate
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The implemented automatic class assumes one connected, audited material,
positive weights, degrees one through four, one homogeneous isotropic
law, one complete planar base clamp and one constant traction on a
different complete feature. The support must bound the control hull.
A second unselected face on that plane would be clamped unintentionally.
The orientation and box define the grid, so changing the chosen tangent
can change the approximation. A refined fitted space and a physical
grid of similar size need not be nested.

A grid can bridge a narrow slot even when the material is connected
elsewhere. Two distant paths in the material can be close in Euclidean
space. One spline spanning the gap can constrain their relative motion.
A crack, contact surface or material jump needs appropriate independent
traces. Inspect thin features against the actual pitch. Connectivity
and a small residual cannot rule out spurious coupling.

When continuity is insufficient
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Suppose a slot bends through a radius of one millimetre. On a grid
with nearly four millimetres between knots, the displacement may be
differentiable everywhere while the stress maximum falls on the wrong
flank. Raising quadrature order can integrate the same coarse field
more accurately. To let that field change over shorter distances,
insert knots in the **physical approximation space**.

For a straight swept wall, refine the two transverse directions together.
Sample the bending of the free wall, using the outward normal to retain
concave portions. Mark a band of cells around the projected curve. At
finer levels compare the local pitch with the radius inferred from
three consecutive points. Subdivide inside the preceding band. The
sweep direction retains its original pitch, including near the end of
the sweep. A sharp termination can therefore demand a different strategy.

Consider a coarse quadratic spline at the edge of a band. Removing it
entirely would leave part of its support uncovered. Keeping it unchanged
alongside all the new splines can introduce dependence. The
`truncated hierarchical B-spline construction of Giannelli, Jüttler
and Speleers <https://doi.org/10.1016/j.cagd.2012.03.025>`_ resolves
this by working in a common fine basis.

#. Discard a coarse function when its entire support lies in the band.
#. Express each surviving function by dyadic knot insertion. In one
   direction the four coefficients of the quadratic refinement mask
   are one quarter, three quarters, three quarters and one quarter.
#. Remove the terms whose fine supports lie wholly in the band. Activate
   each of these fine functions once with an independent coefficient.
   Repeat the truncation at each finer band.

The resulting functions sum to one before support extension and
clamping. They are combinations of simple-knot quadratic splines,
so the first physical derivatives still agree across a band edge.
For integration, find the leaf containing the physical point, evaluate
its 27 local tensor functions and apply the level extraction matrix.
The same matrix must act on the gradients used for stress recovery.

The mixed-level implementation uses a local affine fit of weak coefficients
at Greville sites instead of the full-grid quadratic extrapolation above.
It checks constant and linear reproduction of the donor rows. This gives
no guarantee of quadratic completeness after extension. When testing
integration sensitivity, freeze these rows too. A small change in an
integrated support fraction can otherwise change the set of unknowns.

To check localization, offset a curve a fixed physical distance into the
material and compare stresses at identical stations. Examine both tips,
the magnitude and location of each peak, and the difference over the whole
profile. Two nearly equal local peaks can exchange rank as the space
changes. A stable profile does not always determine a unique maximum.


3. Integrate with the geometry, assemble on the grid
-----------------------------------------------------

Follow one point into the stiffness matrix
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#. Take a certified restriction of a parent. Subdivide its parameter
   intervals into integration panels. The physical rule estimates their
   number from lengths of the restricted mapping's sampled lines in grid
   units. Use the tensor product of positive Gauss rules.
#. At a node :math:`\xi_q`, evaluate the rational position and tangents.
   Multiply the panel weight by :math:`D(\xi_q)`, including the scale
   from the parameter restriction exactly once. A nonpositive interior
   measure fails the check. No inverse of J is needed for U.
#. Locate the physical point in the grid. Determine the 27 active
   functions, or first add the weighted monomials below to that cell.
   A grid cell may receive points from many parents. No integration point
   is generated in empty space merely because the grid extends there.
#. For each exterior load region integrate the trace against traction.
   The surface factor is :math:`\|X_s\times X_t\|`, with the appropriate
   subface scaling. Check the resultant against traction times loaded area
   for a constant load. Internal interfaces contribute no external load.

.. figure:: ../_static/atlas/physical-moments.svg
   :class: atlas
   :alt: Five of sixteen quadrature nodes fall in a single Cartesian cell after mapping a square to a trapezoid.

   A two-dimensional example with ``x = s`` and ``y = t (0.4 + 0.6 s)``.
   Follow the orange points. One comes from the upper right parameter
   panel but lands below the physical midline. The dashed panel boundary
   and the solid knot line are different. The right view expands the
   outlined cell into its local coordinates.

For two-point Gauss in each half interval, the first upper abscissa is
approximately 0.606. The point with both parameters equal to this value
lands near (0.606, 0.463). Its physical weight is its parameter weight
times 0.763, the local determinant to three decimals. The lower right
physical cell receives five samples from two panels. This small rule
illustrates the bookkeeping. It does not exactly integrate the curved
preimage of the horizontal cut.

Why 125 numbers per occupied cell suffice
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Inside a physical grid cell each gradient product has degree at most four
**in each coordinate**. Differentiating a quadratic in one direction
leaves both transverse degrees at two. With constant elastic moduli every
entry of the stiffness integrand can therefore be written in the tensor
monomials through degree four. For a grid cell G accumulate

.. math::

   M_{abc}(G)=\sum_{q:\,X_q\in G} w_q D_q\,
        t_{q,1}^{a} t_{q,2}^{b} t_{q,3}^{c},
        \qquad 0\le a,b,c\le4.

Here t is the local fraction in G. The sum of the zeroth moments
approximates total volume. Contracting the 125 moments with the polynomial
coefficients of each stiffness entry produces the same operator as
evaluating that entry at every sampled point, up to roundoff.
The smaller degree-two subset also gives the support integrals.
This is exact compression **of the chosen quadrature**.

.. important::

   A Gauss rule with q points integrates polynomials through degree
   :math:`2q-1` on one interval. A rational map and a Cartesian knot plane
   crossing a native parameter panel break that simple argument. The
   quadrature does not cut each panel exactly at every grid plane.
   Even a positive volume sum can miss a thin sheet. Compare quadrature
   orders at fixed grid and check whether the active space changed.

4. Refine the physical field
------------------------------

Place the next functions without a reference solution
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

An accurate linear solve tells us little about the modes absent from
its discrete space. Which leaves of a **physical grid** need more
functions? This rule applies to the automatic :doc:`immersed hierarchy
<../how-to/refine-physical>`, not to fitted macro refinement.

**Start with the solid.** On a concave swept wall, sample the bend
normal to the sweep. Use two transverse levels as a pilot where the
depth budget allows it. The next step can continue the band near tight
bends. Without such a sweep, seed a spatial grid around rapid changes
of surface normal, nearby opposing sheets and changes of boundary
conditions. Loading can make two similar tips behave differently.

**Measure imbalance in physical coordinates.** Take a leaf K of the
background grid. Only its intersection with the material contributes
to equilibrium. Use its shortest physical side as the local length.
With no body force and prescribed traction on the natural boundary,
compute

.. math::

   \eta_K^2 =
     h_K^2\int_{K\cap\Omega}
       \lVert\operatorname{div}\sigma_h\rVert^2\,dV
     + h_K\int_{K\cap\Gamma_N}
       \lVert\sigma_h n-\bar t\rVert^2\,dA.

The first term tests force balance inside the material. The second
tests loaded faces and traction-free walls, where the target traction
is zero. Clamp tractions are reactions and must be excluded. For a
homogeneous material and a single physical C¹ displacement field
the internal stress traces agree. An internal traction-jump indicator
alone would miss this error. A piecewise C⁰ field or a material jump
would require a separate check of interface fluxes.

Differentiate the local quadratic splines twice. The isotropic operator is

.. math::

   \operatorname{div}\sigma_h =
     \mu\Delta u_h+(\lambda+\mu)\nabla(\nabla\!\cdot u_h).

The square uses monomials through degree four per coordinate. Reuse
the physical moments from stiffness assembly. On the boundary,
evaluate one-sided stresses at fixed Gauss stations on native faces.
Assign each station to the containing leaf. These surface samples
can miss variations below their spacing.

**Choose cells and rebuild the basis.** Sort the squared contributions
by decreasing value. Take the smallest prefix carrying at least half
their sum, add a neighbouring band and preserve the paired clamp
coefficients. The first three swept splits halve only transverse
pitches. Subsequent splits halve all three pitches in selected regions.
In the spatial case all splits are three-dimensional. Activate fine
splines whose supports fit inside the refinement region. Express the
coarser functions in the next basis and truncate contributions covered
by those fine splines. This preserves physical C¹ continuity across
level changes. Every native volume stays intact.

This indicator guides refinement; it is not a certified stress error
bound. For support conditioning, see the review and the extension paper
in section 2. Distinguish polynomial reproduction, a stability estimate
and a numerical support threshold.
