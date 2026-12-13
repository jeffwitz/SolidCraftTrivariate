When can two patches share a gradient?
======================================

Follow one horizontal grid line across a vertical edge. Both patches
give the same displacement on the edge. Does a material line crossing
it also leave with the same slope? That second question matters because
strain uses **derivatives** of displacement. A perfectly closed seam
can still show a jump in computed stress.

This page describes the optional **selective physical C¹** rule in the
certified Rust polynomial Q2 solver. Each drawing uses two planar cells
and one scalar displacement component. In a volume the edge becomes a
face and the same equations apply to each of three components. All
constraints act on the field. The CAD control points stay fixed.

Read the edge contract
----------------------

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
-------------------------------------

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
------------------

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

What the volume solver actually verifies
-----------------------------------------

#. **Incidence.** Reconcile partial faces on the temporary conforming
   partition. Pair complete faces by nine shared Q2 trace identities.
   Align the corners and tangent axes. A nearby surface alone creates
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

Enable it with ``--auto-continuity`` on ``scripts/solve_native.py``
with ``--engine rust --field certified-polynomial-q2-c0``. The default
keeps C⁰. See the `contract and checks <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/automatic-q2-continuity.md>`_
and :doc:`automatic-continuity` for the distinct strip and pocket rules.

What changes on the analytical shaft?
--------------------------------------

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
metric. Its energy bias is still larger. The classical twist pulls back
to a rational field on the cylinder. Continuity alone cannot restore a
missing function. These rational controls are research runs.

For the risk of overconstraining traces, see :doc:`continuity-experiments`
and `Collin, Sangalli and Takacs <https://arxiv.org/abs/1509.07619>`_.
