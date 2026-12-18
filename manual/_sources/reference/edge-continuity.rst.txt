When can two patches share a gradient?
======================================

See :doc:`cad-to-iga` for the complementary construction with a single
physical spline space crossing the joins. :doc:`field-contract` shows
what happens when the transformation needs a higher-degree trace.

Continue with :doc:`atlas-protocol` to see which geometric changes survive
extraction and which mechanical checks still fail after matching gradients.

Follow one horizontal grid line across a vertical edge. Both patches
give the same displacement on the edge. Does a material line crossing
it also leave with the same slope? That second question matters because
strain uses **derivatives** of displacement. A perfectly closed seam
can still show a jump in computed stress.

Parts 1 and 2 describe the optional **selective physical C¹** rule in the
certified Rust polynomial Q2 solver. The first example uses two planar cells
and one scalar displacement component. In a volume the edge becomes a
face and the same equations apply to each of three components. All
constraints act on the field. The CAD control points stay fixed.

First, :ref:`see what continuity buys <edge-benefit>` on two patches and
on the analytical shaft. Then :ref:`build the constraints automatically
<automatic-edge-construction>` from geometry, including the cases where
the solver deliberately keeps C⁰. Part 3 explores smooth deformations
on a fixed volume. :ref:`Part 4 <compatible-cubic-lines>` returns to the
varying width example and changes the volume parameterization itself.

.. _edge-benefit:

Part 1. Why share a gradient?
-----------------------------

Read the edge contract
~~~~~~~~~~~~~~~~~~~~~~

.. figure:: ../_static/atlas/edge-jets.svg
   :class: atlas
   :alt: Three pairs of grids share a vertical edge. Inward arrows have a constant ratio, a change of direction or a varying ratio.

   Black dots mark the same three edge positions. Orange arrows show
   half a unit of inward parameter travel on each side. Compare their
   **directions and relative lengths** at all three heights.

Let :math:`t` run up the edge and :math:`s` run from zero to one
**into each patch**. Reverse the second edge ordering first if necessary.
Take the left map :math:`X_L(s,t)=(-s,t)`. Each right map below shares
the entire trace :math:`X_R(0,t)=(0,t)`.

.. list-table::
   :header-rows: 1
   :widths: 23 30 47

   * - Right map
     - Inward derivative
     - Decision and reason
   * - :math:`(2s,t)`
     - :math:`(2,0)`
     - **C¹**. A single scale of two works everywhere.
   * - :math:`(2s,t+s/4)`
     - :math:`(2,1/4)`
     - **C⁰**. The right derivative includes a tangential component.
   * - :math:`((1+t)s,t)`
     - :math:`(1+t,0)`
     - **C⁰**. Opposite directions alone are insufficient. The scale changes along the edge.

For the sheared pair, try the perfectly smooth field :math:`u(x,y)=y`.
Its left inward derivative is zero and its right one is nonzero.
A rule that merely equated opposite derivatives would exclude this
linear motion. Keeping C⁰ leaves the motion available. A more general
transition could use the tangential derivative too. The current rule
makes no such assumption.

From a common value to a common slope
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. figure:: ../_static/atlas/edge-slope.svg
   :class: atlas
   :alt: Displacement plotted against physical x. The left profile has a kink at zero while the right has matching tangents.

   The vertical coordinate now represents displacement, not position
   in the patch. Dashed orange lines are the one-sided tangents.
   Both examples use the first pair of maps above.

On the left take :math:`u=x+x^2/5`. On the right try
:math:`u=a x+x^2/5`. Every choice of :math:`a` gives the same value at
zero. Only :math:`a=1` matches the physical slope. The two plots use
:math:`a=0.15` and :math:`a=1`. They illustrate admissible fields,
not a smoothing pass on a solution.

Write :math:`d_i=\partial_s(u\circ X_i)` at the edge. By the chain
rule the wider patch travels twice as far in the opposite direction.

.. math::

   d_L=-\partial_x u_L,\qquad d_R=2\partial_x u_R,
   \qquad d_R+2d_L=0\quad\Longleftrightarrow\quad
   \partial_x u_R=\partial_x u_L.

The shared trace already fixes the tangential derivative. With two
independent directions this gives the full physical gradient. Simply
setting :math:`d_R=-d_L` would halve the slope on the wider patch.

Count the unknowns
~~~~~~~~~~~~~~~~~~

.. figure:: ../_static/atlas/edge-dofs.svg
   :class: atlas
   :alt: Two three-by-three Bernstein nets. Sharing the edge removes three unknowns. Three additional ties eliminate the hollow coefficients.

   These are coefficient diagrams in unit parameter squares. Each
   orange segment connects one row of Bernstein coefficients. The
   hollow circles still participate in evaluation.

On one row let :math:`b_0` be the shared endpoint and :math:`b_L,b_R`
the first inward Bernstein coefficients. Differentiating a quadratic
Bézier curve at its start gives :math:`2(b_i-b_0)`. For scale
:math:`r=2` the constraint becomes

.. math::

   2(b_R-b_0)+2r(b_L-b_0)=0
   \quad\Longrightarrow\quad b_R=3b_0-2b_L.

For example, the smooth profile above gives :math:`b_0=0`,
:math:`b_L=-1/2` and :math:`b_R=1`. Apply the relation to all three
rows to match the entire quadratic edge. Equivalently, using **nodal
values** at 0, ½ and 1, the inward derivative is
:math:`-3u_0+4u_{1/2}-u_1`. The two formulas use different coefficients.

For this isolated pair, C⁰ leaves 15 scalar unknowns and C¹ leaves 12.
The analogous two Q2 bricks have 54, then 45, then 36 scalar coefficients.
In a network, constraints can be dependent. The solver eliminates them
jointly before applying supports. If :math:`P` expands independent values
into the full nodal layout, the reduced system uses :math:`P^T K P`
and :math:`P^T f`. Post-processing uses the expanded displacement.

What changes on the analytical shaft?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Open :ref:`the matched FEM maps <shaft-matched-fields>`. On the higher
budget, the **polynomial C⁰ stress error is 1.87 times the FEM error**.
The comparison uses the full stress tensor on a fixed longitudinal
section. The colour maps show signed von Mises differences.

.. csv-table:: Same analytical loading, paired free displacement budgets
   :header: "IGA space","IGA DOFs","IGA error","FEM P2 DOFs","FEM error"

   Polynomial C⁰,24264,9.144%,24342,4.886%
   Polynomial selective C¹,22242,3.090%,22425,4.952%
   Rational C⁰,24264,2.553%,24342,4.886%
   Rational selective C¹,22242,0.845%,22425,4.952%

**Spend the saved coefficients on resolution.** At a fixed partition,
adding constraints narrows the space. On the shaft the polynomial
comparison instead uses four subdivisions per axis for C⁰ and seven
for selective C¹. Finer cells can resolve the end effect while the
constraints control the number of unknowns. The difference measures
both choices together. It does not isolate a benefit from any one seam.

**Check the field weights too.** In :ref:`the same-grid control
<shaft-weight-control>`, rational C⁰ already beats its FEM pair on this
metric. Energy biases across different domains cannot rank the methods. The classical twist pulls back
to a rational field on the cylinder. Continuity alone cannot restore a
missing function. These rational controls are research runs.


.. _automatic-edge-construction:

Part 2. Build the constraints from geometry
-------------------------------------------

The automatic step starts **after** the user selects the continuity
option and **before** the elastic solve. A face contract here means
the data the solver can verify from incidence and the two restricted
maps. No CAD label, hand-picked seam or preliminary stress plot tells
the solver where to impose C¹.

Follow one decision through a network
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. figure:: ../_static/atlas/edge-chain.svg
   :class: atlas
   :alt: Three adjacent cells. Green triples couple A to B. Orange shared points keep B and the sheared C connected at C zero.

   Each dot represents one scalar Bernstein coefficient. A green
   segment is one constraint, not a geometric edge. The hollow
   coefficient can be recovered from its two neighbours.

Use three unit squares with local coordinates :math:`(u,t)` increasing
to the right and upwards. Their maps are

.. math::

   X_A=(u-1,t),\qquad X_B=(2u,t),\qquad
   X_C=(2+2u,t+u/4).

* **A–B.** The inward directions are :math:`(-1,0)` and
  :math:`(2,0)`. At the right boundary of A the inward coordinate
  is :math:`s=1-u`. Its minus sign matters. The ratio is two.
* **B–C.** The directions are :math:`(-2,0)` and :math:`(2,1/4)`.
  The horizontal components suggest a ratio of one. The vertical
  components disprove it. The two sides keep all three shared values.

Start with :math:`3\times9=27` coefficients. Sharing two edges leaves
21. The three green rows are independent here, leaving **18 scalar
unknowns before supports**. Moving the far edge of C down by one
quarter removes the shear. The second join then qualifies at ratio
one and the count drops to 15. The rule has not changed.

Extract the edge data in any orientation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#. **Incidence.** Reconcile partial faces on the temporary conforming
   partition. Pair complete faces by nine shared Q2 trace identities.
   Choose the corner with the smallest shared corner ID. Order the two
   outgoing tangent axes by the IDs of their edge midpoints. Read both
   nets from that corner and verify all nine IDs in order. This removes
   permutations and reversals. A nearby surface alone creates
   no bond. Cells with collapsed-pole constraints skip promotion.
#. **Trace.** Divide each restricted homogeneous Bézier net by the
   weight at the common corner. Check equal tangential degrees and
   identical oriented trace controls, weights included.
#. **First derivatives.** Let :math:`H_i` denote the normalized maps,
   :math:`w_i` their weight component and :math:`q` the common corner.
   The exact test on the face is

   .. math::

      D_i=\partial_s H_i-(\partial_s w_i)(q)H_i,\qquad
      D_R=-rD_L,\quad r\in\mathbb{Q},\quad r>0.

   Subtracting a multiple of the homogeneous point leaves its projected
   derivative unchanged. The solver compares complete coefficient nets
   for one constant ratio. The three arrows in the drawing illustrate
   the rule. Sampling three positions cannot certify a general NURBS map.
#. **Field.** Impose the derivative equation on all nine trace positions
   for each component. The matching Q2 polynomials then agree over the
   face. A regular Jacobian is needed to interpret the physical gradient.
   No pointwise stress is asserted on a singular rail.

A failed promotion test retains an already valid C⁰ bond. Invalid
incidence or failed constraint elimination cannot be repaired by this
fallback. Contact, cracks and material jumps require separate physical
decisions. Use this rule for a homogeneous bonded solid.

Compute the scale without fitting
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For each oriented face, take the boundary layer :math:`P_j` and the
first inward layer :math:`Q_j` of the **geometric** homogeneous net.
The index :math:`j` runs over the edge in 2D or the face in 3D.
Let :math:`p` be the geometric degree normal to that face,
:math:`w=P_{0,w}` the common-corner weight on this side and
:math:`g=Q_{0,w}/w`. The trace and corrected derivative coefficients
used by the code are

.. math::

   T_j=P_j/w,\qquad D_j=\frac{p}{w}(Q_j-gP_j).

Indeed the uncorrected Bézier derivative is :math:`p(Q_j-P_j)/w`.
Subtracting the corner weight derivative times the normalized trace
gives the expression above. This step uses the geometry's own degree
even when the mechanical field is quadratic.

Flatten the four homogeneous components over all trace indices. Take
the first nonzero entry :math:`D_{L,k}` and propose
:math:`r=-D_{R,k}/D_{L,k}`. One entry proposes the ratio. **Every**
entry must then satisfy :math:`r D_{L,j}+D_{R,j}=0` in exact arithmetic,
including the weight components and positions where the left derivative
vanishes. No nonzero pivot, a nonpositive ratio or a ratio outside the
supported storage range leaves the join at C⁰.

Assemble all accepted rows together
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For each matched field position take the shared coefficient :math:`b_0`
and its two first inward neighbours. The row on A–B is

.. math::

   \underbrace{[\,2\quad -3\quad 1\,]}_{[\,r\quad -(1+r)\quad 1\,]}
   \begin{bmatrix}b_A\\b_0\\b_B\end{bmatrix}=0,
   \qquad b_0=(2b_A+b_B)/3.

The earlier diagram solved the same row for the right neighbour.
The implementation prefers eliminating shared endpoints to limit
chains of extrapolation. At a corner a coefficient can occur in
several rows. Assigning it successively from each face could overwrite
an earlier constraint. Instead, form one sparse matrix :math:`C`.

.. code-block:: text

   start with the conforming C0 numbering
   for each complete pair of oriented faces:
       compare trace nets and find one exact positive scale
       if promotion is unsupported, keep the C0 numbers and continue
       for each matched Q2 trace position:
           add [r, -(1+r), 1] at [left inward, shared, right inward]
   compute a basis Z of the nullspace of all rows together
   evaluate the constrained Bernstein basis at the solver nodes

With :math:`n` scalar C⁰ coefficients, the independent count is
:math:`n-\operatorname{rank}(C)`. Any vector :math:`b=Za` satisfies
:math:`Cb=0`. Apply the homogeneous supports and evaluate the resulting
basis at the Q2 nodes to obtain the displacement lift used in the
reduced system above. This construction selects what can be enforced.
Only an error study can say whether the resulting space is accurate.

Check a run
~~~~~~~~~~~

Pass ``--auto-continuity`` to ``scripts/solve_native.py`` with
``--engine rust --field certified-polynomial-q2-c0``. Without the
option the field remains C⁰. Read the diagnostics together.

.. list-table::
   :header-rows: 1
   :widths: 39 61

   * - Output
     - Interpretation
   * - ``c1_cell_pairs``
     - For each promoted join, read the cell index, normal axis and high-side flag for each side. These indices belong to the analysis partition.
   * - ``c1_faces``
     - All promoted analysis face pairs, including internal subdivisions.
   * - ``c1_interparent_faces``
     - The subset crossing distinct CAD parents. A positive total alone does not establish interparent C¹.
   * - ``c0_only_faces``
     - Counted pairs left at shared displacement only.
   * - ``scalar_dofs`` and ``independent_scalar_dofs``
     - Original nodal count and independent scalar count before supports. Neither is the final free vector count.

See `Face, Jet and plan in Rust <https://github.com/jeffwitz/SolidCraftTrivariate/blob/30b221bc/src/mechanical_job/polynomial/continuity.rs>`_,
the `qualification contract <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/automatic-q2-continuity.md>`_
and :doc:`automatic-continuity` for the distinct strip and pocket rules.

For the risk of overconstraining traces, see :doc:`continuity-experiments`
and `Collin, Sangalli and Takacs <https://arxiv.org/abs/1509.07619>`_.

Part 3. Moving a mixed volume through an internal crease
---------------------------------------------------------

Suppose a triangular prism touches a hexahedron. Moving a shared cubic
control ensures that the two sides still meet. It can leave different
slopes on the two sides. In the mixed layouts of
`Thomas et al., figures 56 and 57 <https://coreform.com/products/coreform-iga/reports/usplines/usplines2022.pdf#page=56>`_,
triangles can sit inside a region with reduced parametric continuity.

An alternative for **geometric edits** is to keep the extracted volume as
a reference. Attach a quadratic in the physical coordinates to every
vertex. Its value, three first derivatives and six independent second
derivatives form a *two-jet*. Blend these polynomials locally. A vertex
can affect only the cells joined to it through material faces. Choosing
the identity map at every vertex recovers the reference geometry.
Choosing the same quadratic everywhere reproduces that quadratic.

How can two cells use the same local data when their parameter lines
cross the common face at different angles? Imagine moving a point along
a straight line through the face.

#. On each side project the point onto the same face through second
   order. Keep the change of the tangent plane in this expansion.
   Simply dropping the coordinate transverse to the face generally
   gives different projected velocities.
#. Use these coordinates to blend the contributions of the four face
   edges. Each edge interpolates its two endpoints using physical
   distances. Both neighbours obtain the same face extension through
   second order.
#. Make contributions of the other faces vanish to fourth order at
   the crossing. Their values, first and second derivatives vanish.
   The same argument applies from faces to edges and edges to vertices
   wherever the charts are regular.

The two-sided test must pull a **straight physical path** back to
both cells. This usually requires a nonzero parameter acceleration
to cancel the curvature of each chart. Checking all scalar control
functions matters. Comparing just the undeformed solid can hide a jump.

This construction uses the principle of
`local polynomial blending <https://arxiv.org/abs/1605.00423>`_
and distinguishes data on vertices, edges and faces as in
`mixed surface spaces <https://arxiv.org/abs/2611.40788>`_.
The physical C² property belongs to the new maps of the reference solid.
The original cubic knots have not changed. The argument does not certify
physical derivatives on singular contact rails, the absence of folds
after an edit or the accuracy of an elasticity solution.

.. _compatible-cubic-lines:

Part 4. Change the parameterization of the volume itself
--------------------------------------------------------

Return to the varying width example in Part 1. This time the constructor
may change **where a parameter line runs inside the solid**. Keep the
left strip affine and take :math:`s,t\in[0,1]` on the right. The original
right map is :math:`((1+t)s,t)`. Its speed at the join varies from one
to two. A single ratio of knot lengths cannot match that speed to the
left strip along the entire edge.

.. figure:: ../_static/atlas/edge-speed.svg
   :class: atlas
   :alt: Two identical pairs of strips. The right grid changes inside the second pair. Arrows at the seam become equal in length.

   The arrows show the transverse derivatives at the seam on a common
   scale. The green lines mark equal steps of the two parameters.

Replace the right map by :math:`X(s,t)=(s+t s^3,t)`. Its two endpoints
at a given height still have abscissae zero and :math:`1+t`. The
derivative :math:`1+3t s^2` is positive throughout. This proves that
each physical segment is covered once. At the join, in a common signed
coordinate, the speed is one and the second derivative is zero on both
sides. In cubic Bernstein form the right abscissae are now

.. math::

   0,\qquad 1/3,\qquad 2/3,\qquad 1+t.

Only the inner handles changed. This works here because the ruling is
straight. Moving a handle of a curved boundary could change the solid.
The volume constructor identifies straight fibres from all homogeneous
coefficients. It chooses the same handle rule across a connected sheet
and checks its oriented traces. At a rational band it also accounts for
the derivative of the weights.

How can two smooth directions cross?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Even if the geometry supports a smooth join, every active basis column
must satisfy the derivative equations. Consider an element after one
family of cubic strings has been extracted. On each layer of sixteen
Bernstein sites, write down the sixteen tangential coefficient vectors
for its active columns. Pair them with the same vectors on the other
layers about a candidate join. Check that the endpoint support is exactly
the union of the two disjoint one-sided supports. A missing quadrant can
break this condition.

For each matched string, knot insertion gives a nonnegative extraction
matrix :math:`S` for the new direction. If :math:`E` was the previous
extraction and :math:`D` a row of derivative differences already
cancelled, then

.. math::

   D E = 0 \quad\Longrightarrow\quad D (E S) = 0.

The matched tangential vectors allow the new identities to be checked
one string at a time. The order of directions matters because each pass
changes the columns available to the next one. A blocked direction
retains its crease. The result is a standalone geometric net. It needs
no additional deformation functions from Part 3. It says nothing about
the error of a mechanical field.

The `three-dimensional example <https://github.com/jeffwitz/SolidCraftTrivariate/blob/8254ddfa20e4cada6507b79bbfcd3557a1917c96/docs/results/mixed-compatible-lines.md>`_
counts the joins improved and lost by changing the transverse speeds
and the extraction policy.

When one layer ends at a void
-----------------------------

Consider a section through a crossing. Sweep position is fixed. Each
letter identifies material and the gap has no element.

.. code-block:: text

       height
          ^
          |  +-----------+-----------+
          |  |     U     |     U'    |
          |  +===========+-----------+
          |  |     M     |
          |  | - - - - - |    void
          |  |     M     |
          |  +===========+-----------+
          |  |     L     |     L'    |
          |  +-----------+-----------+ --> depth

Read the double lines as the joins we would like to smooth. M tapers
along the sweep and ends in triangular prisms. A constant step along
height in L and U cannot follow a varying step in M. We can keep M in
place and change speed in its neighbours instead. For each sweep
Bernstein index, read the height of M and divide it by the largest
such height. Scale the corresponding handle offsets in the adjacent
straight intervals by this fraction. Check the derivative ratios on
all coefficients. A rounded cap has its own weight derivative, so the
step against the cap must keep the original gauge.

There is a second test before using the new speed. If only one of the
two walls changes tangent, the difference of the wall heights also
changes tangent. Imposing that speed on the smoother wall could spoil
a smooth join in the sweep direction. Test the old derivative identities
on the proposed ordinates. When a test fails, follow the smooth sweep
joins on this wall to the two ends of the run. Interpolate the speed
linearly between those ends in the old knot coordinate. This preserves
the end values and gives zero second derivative throughout the run.
The price can be a local loss of the proposed height gain. Recheck the
actual extraction and reject a candidate that downgrades any original
join between different input pieces.

The vertical line between L and L' now meets a problem. The height
basis used by L reaches M. At the same height L' ends at a free wall.
Its original clamped basis has different transverse columns. Express
that free end using the restriction of the longer cubic string.
Continuation values come from the one-sided derivatives and are
eliminated by substitution. L' and U' still have separate free
surfaces. No equation connects them across the gap. A second opening can
interrupt the chain along depth. In that case carry a unique missing
restriction along smooth sweep joins between free ends on the same side.
Stop at a closed end or a conflicting prescription.

Why the dashed line? A single cubic interval has four scalar coefficients.
Two first-order end jets consume two each. Asking for a second-order jet
at one end and a first-order jet at the other needs **five** independent
data. Inserting one simple knot gives the fifth coefficient while
preserving second-order continuity inside the box. In a tip prism the
corresponding split is radial. Its new internal join stays at zero order.
The counts alone do not prove compatibility. Check the actual extraction
after all three directions, including each one-sided column at the void.

For comparisons, give a split face the lowest order on its fragments.
Tabulate the new internal joins separately. The
`implementation contract <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/mixed-global-net.md>`_
specifies the material proof and layout selection. This construction
changes the geometric basis on the working partition. The immersed
displacement field still has its own knots and continuity.

.. figure:: ../_static/global-bridge.svg
   :width: 100%
   :alt: The two height rails of a material layer have 62 zero-order joins before extraction. After extraction 29 reach second order, 29 reach first order and four tip joins stay at zero order.

   A section through the two crossed sweeps, now at constant depth.
   The two curves retain their shape. The lower rail gets two matching
   derivatives, the upper rail gets one. The new midpoint knot runs
   between them. The end triangles keep position continuity at the
   short orange joins. The
   `full face ledger <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/mixed-global.md>`_
   counts every original direction and separates internal cuts.

Can a kink come from the fit itself?
-------------------------------------

Consider two cutters with a common sweep coordinate :math:`x`. One
sketch changes arc at :math:`x=x_*`. Both profiles must be evaluated
there to decide which rectangles of material survive. On the other
profile, that station can be in the middle of a smooth source curve.
Fitting the two intervals independently fixes their shared point but
leaves two independently chosen slopes. Even a small angle between
them changes the boundary tangent plane. A subsequent change of speed
cannot remove that angle on the fixed surface.

.. figure:: ../_static/sketch-rails.svg
   :width: 100%
   :alt: At a station, two independent cubic fits have a kink. A joint fit follows the original tangent. A corner with distinct source tangents remains sharp.

   The pale curve is the smooth sketch, the dark curves are the fits.
   Blue segments show tangent handles. Orange marks a fixed point.
   On the right the directions already differ in the source.

Keep a link from each fitted interval to its original homogeneous
curve :math:`(X,Y,W)`. Compare **source** points and slopes before
looking at the fitted control polygons. The physical slope is

.. math::

   m = \frac{Y'W-YW'}{X'W-XW'}.

This ratio is insensitive to traversal direction and rational gauge.
Use it only where the denominator is nonzero. A vertical tangent
terminates the graph description. At a join of distinct curves require
exactly equal points and slopes. This conservative policy retains even
a small angular discrepancy present in the quantized input.

Let :math:`A_0,\ldots,A_3=B_0,\ldots,B_3` be the controls of two
cubic graphs. Denote the projection of :math:`A_i` by :math:`a_i`
and of :math:`B_i` by :math:`b_i`. Positive speeds determine the only
possible ratio of right to left parameter intervals,

.. math::

   k = \frac{b_1-b_0}{a_3-a_2}.

A joint cubic fit can have two continuous derivatives only if

.. math::

   B_1-B_0 &= k(A_3-A_2),\\
   B_2-2B_1+B_0 &= k^2(A_3-2A_2+A_1).

Test the projection first. When its second differences agree, solve the
clamped cubic interpolation system across the break. When they disagree,
or the resulting fit leaves the allowed envelope, try a common slope
and recompute the two neighbouring smooth runs with that end condition.
Keep their other end conditions. The first equation can then hold even
where the second one fails.

The tolerance is measured **from the sketch**. Once a monotone parameter
correspondence :math:`T` has been fixed on an interval, the ordinate
error of a candidate :math:`y` is bounded by checking both signs of

.. math::

   \pm [Y(T)-y W(T)] \leq \delta W(T)

in Bernstein form, with positive weights. Use the same test for the
abscissa. Here :math:`\delta` is half the geometric tolerance. If the
coefficient test is inconclusive, restrict the three polynomials
:math:`T,x,y` together and test every child. This subdivides a proof,
leaving the solid partition alone. Retain the certified fit if the new
one cannot be proved. The two fits can give slightly different volumes.

Finally rebuild the material intervals and test the extraction columns
in the volume. A matched pair of wall tangents cannot by itself certify
all transverse joins at a partial face or a prism tip. The
`paired construction study <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/sketch-rails.md>`_
counts the recovered orders separately from those of the mechanical field.

Why inspect the opposite wall?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In the section above, the taper thickness is :math:`H(x)-L(x)`.
A gain on the low wall alone can have a cost on an entire strip.
If :math:`L'` is continuous while :math:`H'` jumps, the proposed
speed inherits the jump. To protect the new low-wall derivative,
the extraction can give up matching the height derivatives along
the strip. The coupled construction therefore stops a proposed
run on **both** height rails at a source corner of either one.
It can retain a small fit discrepancy on a smooth wall. Compare the
resulting orders face by face, including losses in other directions.
