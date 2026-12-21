Why the displacement field moved off the CAD patches
====================================================

**Scope: earlier fitted trials and the physical-grid control.** The
ordinary automatic Rust study can use an immersed C¹ field on eligible
native inputs after testing the straight sweep. The :doc:`shared
crossing <shared-volume>` has a separate, explicitly **fitted** worker.
Its :doc:`affine-corrected THB field <../explanation/fitted-thb>` is not
the failed constrained approximation below. Nor does its success erase
these failures.

In the immersed calculation here the material still occupies the union
of certified trivariate NURBS volumes. Their maps place integration
points and carry loads. A separate Cartesian grid carries displacement.
Calling this result *isoparametric NURBS IGA* would misidentify the
unknowns, the continuity and the source of the discretization error.

The reason for the change was a failed local stress check on a solid
with **two intersecting cuts**. We could integrate the fitted equations,
solve them to a small residual and reduce jumps on many interfaces.
Some one-sided stresses remained implausible. Enforcing every available
derivative constraint also made one trial almost rigid. Moving the field
removed the dependence of its gradients on thin parameter directions.
An independent FEM check then exposed a second problem, insufficient
resolution around the two tips.

**Follow-up:** :doc:`atlas-protocol` compares two displacement spaces on
the same end-fan atlas. That direct-atlas experiment was also immersed.
It does not validate the failed constrained field.

.. figure:: images/material-sections.png
   :class: atlas
   :alt: Two perpendicular cuts through the same coarse solution. The circular marker locates a sampled maximum beside the internal opening.

   The original uniform physical grid, 14,316 free displacement components.
   The marker locates the largest exported sample. Section 6 revisits
   this apparently smooth field at fixed physical distances from the wall.

Jump directly to :ref:`opposite sides of one seam <crossed-field-seam>`,
:ref:`six fields on two sections <crossed-field-maps>`,
:ref:`the tips after THB <field-after-thb>` or
:ref:`the chart-local THB trial <chart-thb-trial>`.

.. contents:: Follow the decision
   :local:
   :depth: 2

Read :doc:`cad-to-iga` for the derivation of the weak form and the
construction of the integration atlas. Here the question is what one
may conclude from a particular **solution**. All examples use small
strains, one homogeneous isotropic material and bonded internal joins.

1. What the name of the method promises
---------------------------------------

Let :math:`x=F_a(\xi)` map a unit cell into parent :math:`a`. Write
:math:`F_a=P_a/W_a` with a vector numerator and a positive weight.
The same elastic energy can be minimized over very different spaces.

.. list-table::
   :header-rows: 1
   :widths: 23 38 39

   * - Displacement space
     - Where a basis function lives
     - Consequence for the calculation
   * - Isoparametric NURBS
     - The same rational basis as the geometry, or a compatible refinement
       that contains its coordinate functions.
     - Physical affine motion is representable locally. Assembly still
       needs compatible traces and admissible functions near collapses.
       The general high-degree case remains open.
   * - Fitted straight sweep
     - One rational section times cubic axial functions. Match the oriented
       traces on every face and the physical slopes on selected axial joins.
     - The section and the layer height must support the same derivative
       transfer. No general C¹ claim across vertical seams or a blind floor.
   * - Fitted polynomial Q2
     - A tensor quadratic on each temporary parameter cell, pulled
       into the solid through its map.
     - Shares values at reconciled faces. Physical C¹ is selective.
       A curved rational map can put a rigid motion outside the space.
   * - Fitted Q2 with denominator W
     - A quadratic numerator divided by the geometry weight.
     - Useful on compatible maps such as the shaft. Check numerator
       degree, weights and coupling before calling it isoparametric.
   * - Immersed physical Q2
     - One Cartesian B-spline field restricted to material. The optional
       truncated hierarchical B-spline (THB) space adds local resolution.
     - Every artificial join sees the same field. The computational
       grid can couple nearby walls through a void. Supports and boundary
       conditions require separate checks.

The original isoparametric idea is described by
`Hughes, Cottrell and Bazilevs <https://doi.org/10.1016/j.cma.2004.10.008>`_.
Here *fitted* describes how the displacement follows a chart. It
does not specify its degree or weights. *Immersed* describes where
the displacement basis is built. It says nothing about whether the
boundary is represented by triangles. Both native routes integrate over
the same material, including partial interfaces. Neither needs a surface
Boolean to reconstruct the interior.

**Which route runs?** The common native Rust driver at its initial
resolution first considers :doc:`certified-sweeps` for an untreated
extrusion, full start clamp and constant end load. When the sweep is
unavailable, the physical profile on a native history requires an empty
refinement plan, one homogeneous material, a full three-component clamp
on a complete exterior supporting plane, one constant traction on a
different whole feature and quadrature order at least four. The uniform
grid is a preview. Adaptive THB is an explicit choice.

An unsupported support or load pattern can select a fitted study during
preparation. A failed geometry certificate or numerical failure stops
the calculation. An explicit physical THB request must fail if ineligible.
A direct fitted solve, a fixed-family rational solve and the optional
external engines have their own contracts. **Changing a support can
therefore change the space even on identical CAD.** Compare actual
field identities before comparing results. See the
:doc:`replay and identification guide <../how-to/check-field-contract>`.

2. Three questions about the Jacobian
--------------------------------------

Can a gradient be evaluated?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

At an interior quadrature point we already know the parameters.
For one scalar displacement component solve the local three-by-three
system

.. math::

   J_a^T g_a = \nabla_\xi \widehat u_a,\qquad
   J_a = D_\xi F_a,\qquad g_a = \nabla_x u_a .

This requires neither a global inverse map nor a search for the parent.
Locating a probe given only its physical coordinates is a separate
problem. At a singular point with :math:`\det J_a=0` the matrix has no
inverse. More arithmetic precision cannot restore its rank.

A well-defined physical gradient can nevertheless have a finite limit.
For :math:`\widehat u=b\cdot F_a+c` the right-hand side is exactly
:math:`J_a^T b`, so the interior solution is :math:`b`. Its limit
is known from the **field identity**. The singular matrix alone cannot
determine that limit. A pseudoinverse could discard the missing component.

Does the stiffness integral exist?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For a constrained scalar basis function :math:`\widehat N` a useful
sufficient check for the gradient part of its energy is

.. math::

   \int_{\widehat K}
   \frac{\|\operatorname{cof}(J)\nabla_\xi\widehat N\|^2}
        {\det J}\,d\xi < \infty .

Use the actual admissible combinations of coefficients. At a rail with
determinant comparable to :math:`s+t`, the substitution
:math:`(s,t)=(r,rv)` covers one transverse triangle. The area factor
:math:`r` cancels the worst reciprocal power. Exchange the distances
for the second triangle. At a collapsed edge with a quadratic zero the
same estimate would leave :math:`1/r`. The tied trace must supply a
further cancellation. See :doc:`singular-maps` for the exact pole,
vertex and ordered-sector conditions and
`Takacs and Jüttler <https://ag.jku.at/pubs/2011tj.pdf>`_ for examples
of finite and divergent stiffness integrals.

Interior samples alone cannot prove this result. The current fitted
certificate applies to its specified basis and constraints. A proposed
higher-degree rational field must recheck the admissible combinations,
including all collapsed traces. No determinant floor, dropped integration
point or artificial compliance is implied.

How reliable is a computed stress?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Write :math:`e` for an error in the fitted parameter derivative. At a
regular point the gradient error it induces satisfies

.. math::

   \delta g=J^{-T}e,\qquad
   \|\delta g\|_2 \leq \frac{\|e\|_2}{\sigma_{\min}(J)} .

A small singular value amplifies the component of :math:`e` in the
corresponding parameter direction. A chart can be strictly regular and
still have this problem. A perfectly represented affine motion can be
accurate on the very same chart. Improving integration of the energy
leaves any missing displacement modes missing. A small global residual
only checks the equations on the chosen space.

3. A straight line that defeats a rational Q2 field
---------------------------------------------------

For a translation and an arbitrary linear displacement to belong to a
space with denominator :math:`W`, the numerator space must contain all
four polynomials :math:`W,P_x,P_y,P_z`. These are precisely the
numerators of the constant function and the three physical coordinates.
On a tensor Bézier cell, vanishing third forward differences along every
control line test membership in Q2 exactly. A stored degree above two
alone is inconclusive because the polynomial could be degree elevated.

Take an actual line in a native pocket fillet. Its axial homogeneous
controls are :math:`(9450,9500,12700,19200)` and its weights are
:math:`(1200,1200,1600,2400)`. In millimetres,

.. math::

   W(t)=1200(1+t^2),\qquad z(t)=\frac{63+t}{8},
   \qquad P_z(t)=W(t)z(t).

The coordinate is linear in this parameter. Its **required numerator**
is cubic. Impose unit axial strain by interpolating the displacement
:math:`u_z=z` at the two ends and midpoint with a quadratic numerator.
Subtract the target. The cubic leading coefficient is 150 and the
three interpolation errors vanish, hence

.. math::

   u_{h,z}(t)-z(t)=
       -\frac{150\,t(t-\tfrac12)(t-1)}{W(t)} .

.. figure:: ../_static/atlas/affine-weight.svg
   :class: atlas
   :alt: A linear axial coordinate, the error of its Q2 over W interpolant and the derivative error. All three displacement nodes agree despite different slopes.

   All panels use the same parameter t. The middle curve is the error
   in micrometres. The last curve differentiates it with respect to z.
   At the midpoint the displacement error vanishes and the strain
   error is +0.20 per unit imposed strain. This kinematic test requires
   no load, stiffness matrix or quadrature.

The :ref:`shaft weight control <shaft-weight-control>` demonstrates why
weights helped on a compatible O-grid. The
`native affine check <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/affine-admission.md>`_
found four failing edge cells among five on the filleted pocket.
All 36 accepted held-out fillets had at least one failing source cell.
This rules out a universal Q2/W replacement. It leaves open a space
with sufficient numerator degree. Subdivision can reduce approximation
error while a genuine cubic remains cubic on every nonempty interval.


4. Where physical C¹ is possible
---------------------------------

Two derivative spaces must agree
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

On an artificial internal face match the displacement trace first.
Reorient both sides and restrict them to the *same* subface before
comparing derivatives. Common tangential derivatives follow from the
shared differentiable trace. With a single choice of normal, the
remaining test is equality of the physical normal derivative for each
component. At regular points this gives equal gradients, strains and
stresses under the same constitutive law. Across an actual material
interface, equilibrium calls for continuity of traction. A full stress
match there can be physically wrong.

Let :math:`d_A,d_B` be **inward** coordinate vectors on opposite sides
of the face, and let :math:`a,b` be its common tangent vectors. A
transition of the geometry induces a linear condition on a scalar
displacement with trace :math:`g`,

.. math::

   d_B=-r\,d_A+\alpha a+\beta b,\quad r>0
   \quad\Longrightarrow\quad
   \partial_B\widehat u_B+r\,\partial_A\widehat u_A
   =\alpha\,\partial_s g+\beta\,\partial_t g .

Here the derivatives on the left are taken along the two inward
parameters. Equal parameter derivatives would usually give the wrong
physical slope. A T-junction introduces a further change of parameter
scale on each restricted side. The fitted compiler can prove constant
transverse scaling and a restricted class of affine tangential shifts
by identities on homogeneous control nets. It assembles the admitted
relations together. See :doc:`edge-continuity` and the
`fitted contract <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/automatic-q2-continuity.md>`_.
A retained C⁰ label means a gradient match is **not guaranteed**.
A particular solution may still have equal gradients there.

A counterexample without a singularity
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Take a two-dimensional section. On both sides let the inward parameter
and the trace parameter range from zero to one. Set

.. math::

   F_A(r,s)=(-r,s),\qquad F_B(r,s)=((1+s)r,s).

These inward coordinates have opposite orientations. Both maps have
full rank, with absolute determinants 1 and :math:`1+s`. They share
the line :math:`x=0`. Extruding the section unchanged adds a third
coordinate and exactly the same obstruction in a volume.

Ask for the smooth scalar field :math:`u(x,y)=xy^2`. On the join its
value is zero. The inward slopes are :math:`-s^2` and
:math:`(1+s)s^2`. The second one is cubic. A quadratic through its
three nodal values gives :math:`(5s^2-s)/2`. Subtracting the required
slope gives :math:`-s(s-1/2)(s-1)`.

.. figure:: ../_static/atlas/variable-speed-join.svg
   :class: atlas
   :alt: Two regular grids share a vertical edge. The right grid widens towards the top. Its quadratic slope agrees at three points and departs between them.

   The shared edge is orange. Black markers indicate the three
   interpolation stations. Divide the slope defect on the right by
   :math:`1+s` to get the physical x-derivative defect on B.

There are two ways to get a misleading result. Matching only at the
nodes hides the jump. Requiring exact equality with Q2 on both sides
forces the quadratic coefficient of the slope on A to vanish because
multiplication by :math:`1+s` must stay quadratic. A bending mode has
disappeared. Many such restrictions meeting at an edge can leave a
system with very little flexibility. **A higher C¹ count can coincide
with a worse displacement solution.**

On this example a cubic in the trace direction on B can carry the
missing mode. A physical tensor Q2 space can already represent
:math:`xy^2` before supports. This is a local example of a degree
requirement. General rational transitions may require richer traces
on both sides. The approximation issue is studied by
`Collin, Sangalli and Takacs <https://arxiv.org/abs/1509.07619>`_
for planar patches. `Kapl and Vitrih <https://arxiv.org/abs/2101.00404>`_
construct C¹ spaces on **trilinearly parameterized** multi-patch
volumes. Extending those results to singular rational volumes with
partial faces needs additional work.

5. What failed on the two intersecting cuts
--------------------------------------------

The archived solid has 86 native parents. Their exact restrictions
give 622 integration cells. The base at z = 0 is clamped, the opposite
end at z = 50 mm carries −1 MPa in the z direction and other exterior
faces are free. Young's modulus is 70,000 MPa and Poisson's ratio is
0.33. The internal joins carry no contact law or material change.
Keep the sharp end of the lateral cut at y = 15 mm distinct from an
artificial seam inside the material.

Separate inversion from integration
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

There are 526 regular cells, 92 with simple singular edges and four
handled by ordered sectors. A separate six-point Gauss grid per axis
gives 134,352 invertible interior Jacobians. It deliberately misses every
boundary zero. At order 16 the fitted solve uses 802 integration panels
and 3,284,992 quadrature points. The extra panels describe how to
integrate. They create no new displacement coefficients.

Count what is actually coupled
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The :doc:`fitted replay <../how-to/check-field-contract>` at the
archived order 16 gives 8,625 free displacement components at the
initial resolution. The face counts below refer to **pairs of cell
faces**. A partial parent interface can contribute several pairs.

.. list-table:: Fitted polynomial Q2 with automatic selective continuity
   :header-rows: 1
   :widths: 44 18 19 19

   * - Location
     - Pairs
     - C¹ enforced
     - C⁰ only
   * - Inside one parent
     - 728
     - 597
     - 131
   * - Between distinct parents
     - 530
     - 164
     - 366
   * - All internal faces
     - 1,258
     - 761
     - 497

A report of 761 smooth joins alone hides that most of them are internal
to a parent. The projected residual is about :math:`9.4\times10^{-13}`.
It measures force balance against the available test functions.
It cannot test the work of a missing mode. The counts describe this
one replay, not an acceptance rate for other geometries.

At 12 by 12 interior Gauss stations per face, the largest difference
in von Mises stress on the 164 C¹ pairs between parents is about
0.0000011 MPa. The next comparison shows what can happen on one of
the remaining 366 pairs. A small gap on a smooth pair tests continuity.
It cannot establish that either side predicts the correct stress.

.. _crossed-field-seam:

One face, two answers
~~~~~~~~~~~~~~~~~~~~~

.. figure:: images/field-seam.png
   :class: atlas field-comparison
   :alt: Three columns compare opposite sides of an internal seam. High stresses on A largely disappear on B. FEM and immersed THB give low single-valued samples here.

   Each panel uses the same oriented face parameters, s horizontally
   and t vertically. The 192 by 192 points are interior cell centres
   in that parameter square. The colour scale is logarithmic. Distances
   in this drawing are not distances in millimetres. Read down each
   fitted column to compare **the same physical positions**.

On one C⁰ subface, the direct polynomial check gives about 71,589 MPa
on side A and 1.38 MPa on B at the same station. The displacement
agrees. Differentiating the stored coefficients at 60 decimal digits
reproduces the discrepancy. This checks evaluation of those coefficients,
without increasing the precision of the original solve.
At this station the two determinants are positive. The ratio of largest
to smallest singular value of the unit-cell Jacobian is about **10.8
million** on A and **16** on B. Inverting A is possible. Its inverse
can amplify a small transverse derivative error enormously. This ratio
describes the local change of coordinates, not the global stiffness
matrix or the stress error.

The station came from a separate 12 by 12 Gauss screen. A different
sample grid gives different extremes.

The rational trials also have a large one-sided defect on this face.
They include the physical coordinates locally. A rotation test alone
would have missed the problem. The last column samples the independent
FEM and the immersed THB field at the same points. The FEM has its own
element boundaries. Its convergence checks concern the offset profiles,
so this face comparison is diagnostic only.

Why several plausible repairs were insufficient
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

These are separate historical experiments. Each changed a different
part of the discrete problem. Read the failure in each row before
using an apparent improvement as a selection criterion.

.. list-table::
   :header-rows: 1
   :widths: 25 36 39

   * - Attempt
     - Apparent success
     - Check that still failed
   * - `Enforce every sampled derivative row <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/blockers/2026-12-15-full-jet-locking.md>`_
     - More gradient relations held.
     - Only 1,083 free components remained. Half the external work fell
       from about 1.662 to 0.00375 N mm. This is a locking warning.
   * - `Match more transverse derivatives <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/blockers/2026-12-15-matched-jets.md>`_
     - One pair improved from 0.131 MPa to below
       :math:`3\times10^{-9}` MPa in sampled von Mises jump.
     - Other pairs still failed. Passing selected faces says little
       about the most compressed direction elsewhere.
   * - `Add physical products and eliminate auxiliary variables <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/blockers/2026-12-15-product-schur.md>`_
     - The reduced solve passed the algebraic check with 33,942 free
       displacement components at order 12.
     - Local traction defect 0.19253 MPa, above the 0.1 MPa criterion.
   * - `Move the internal transition <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/blockers/2026-12-15-tip-transition.md>`_
     - At order 12 the bounded transition reduced the largest sampled
       von Mises jump from 2.450 to 0.955 MPa on a 5 by 5 grid.
     - Local traction defect rose from 0.313 to 0.380 MPa. Sampling the
       modified field at 12 by 12 stations exposed a 3.033 MPa jump.

A further check on the bounded trial reproduced a displayed value
near 1,197 MPa by differentiating stored coefficients at high precision.
The `one-sided checks <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/physical-grid.md>`_
also found much larger values near seam ends. These are diagnostics of
that failed fitted trial. They are **not material strength predictions**.
Averaging across the interface would have hidden useful evidence.

The `change of default <https://github.com/jeffwitz/SolidCraftTrivariate/commit/ef57b5e323657cc848024971c79b3688139e980a>`_
therefore targeted two effects together. A single physical field can
represent affine motion independently of the degree of the maps. Its
derivative has one value at a material point, independently of the
choice of chart. Neither property requires inversion of a thin direction
in a displacement basis. The failed trials leave the general fitted
problem open.


6. What immersion fixes and what it leaves open
-------------------------------------------------

A single derivative
~~~~~~~~~~~~~~~~~~~~~

Let :math:`B_i` be Cartesian tensor splines. On the material set
:math:`U_h(x)=\sum_i B_i(x)d_i`. At a quadrature point in a native
chart the integrator uses

.. math::

   x_q=F_a(\xi_q),\qquad
   m_q=w_q\det J_a(\xi_q),\qquad
   \nabla U_h(x_q)=\sum_i d_i\otimes\nabla B_i(x_q).

The weight includes the integration panel map. The gradient uses
the Cartesian pitches and frame. The CAD Jacobian remains in the
measure. The field has one derivative wherever the simple-knot
quadratics are C¹, including across artificial CAD interfaces.
No projection or averaging of recovered stresses is involved.
Truncating a nested, compatible C¹ hierarchy preserves that property.

There is a price for this independence.

* A support crossing a narrow gap can couple opposite walls because
  they share a coefficient. Check the physical pitch against the gap,
  refine and compare the two walls independently.
* A basis function barely meeting material can have very small stiffness.
  The implementation extends weak coefficients from sufficiently supported
  neighbours, preserving quadratic coefficient sequences. This changes
  the trial and test spaces. The support threshold and stencil choices
  are engineering rules. See `Burman et al. <https://arxiv.org/abs/2205.06543>`_
  for the extension principle.
* A clamp on an exterior grid plane can be enforced by pairing the two
  cardinal coefficients with equal boundary values and opposite signs.
  An arbitrary curved support needs another construction. A changed
  boundary selection can invalidate this profile.

Where integration error goes
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The fitted route uses the certified Gauss, Duffy or sector plan.
The physical route uses positive composite Gauss rules **on native
parameter panels**. A physical knot plane may cut across such a panel.
Even when the CAD description is exact, integrating the polynomial
pieces of a Cartesian spline this way incurs numerical error.

On each Cartesian leaf the products of first derivatives fit in tensor
degree four. Accumulating the sampled moments through that degree
preserves the sampled operator. It does not certify the exact volume
of a cut leaf. Second derivatives can jump across a knot. For zero
body force an equilibrium indicator on a leaf K uses its smallest
pitch and the prescribed traction, including zero on free faces,

.. math::

   \eta_K^2 = h_K^2\int_{K\cap\Omega}
      \|\operatorname{div}\sigma_h\|^2\,dV
   + h_K\int_{K\cap\Gamma_N}\|\sigma_h n-\bar t\|^2\,dA .

The physical C¹ field in one material has no internal traction jump.
A piecewise fitted C⁰ estimator would also need interior flux terms.
Check marking by holding the displacement fixed and changing the
integration rule. The `panel replay <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/thb-panel-check.md>`_
found some changes of leaf membership and retained the pilot rule
under its prespecified bulk criteria. The
`knot split experiment <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/knot-split-quadrature.md>`_
failed its gates. Neither study proves that errors on individual leaves
are uniformly small. `Divi et al. <https://arxiv.org/abs/2202.08763>`_
provide background on residual marking in stabilized immersed analysis.
The project indicator is a diagnostic, with no guaranteed conversion
to a percentage error in the peak stress.

.. _crossed-field-maps:

Why a smooth picture was still wrong
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. figure:: images/field-sections.png
   :class: atlas field-comparison
   :alt: Two XZ sections, with FEM, two rational fitted IGA trials, fitted polynomial Q2, uniform immersed splines and adaptive immersed THB. The fine grid resolves a narrow peak at each end.

   Read down each section. All panels use 0–16 MPa on the same 0.05 mm
   raster. The ring marks the largest sample in that window. Counts
   are free displacement components over the full solid. The thin bands
   in the fitted fields follow internal partitions. The two bright tips
   in the FEM remain visible after immersed THB refinement.

**What to look for.** Start on the right of the first opening.
The native-degree rational trial spreads the concentration. Raising
low degrees to at least two improves the space but leaves visible seams.
The independent polynomial field selects the other tip. The uniform
immersed solution removes the seams yet places the concentration too
far up the flank. Refinement is needed to bring it back to the tip.
The compressed join in the previous figure lies outside these windows.

.. figure:: images/field-differences.png
   :class: atlas field-comparison
   :alt: Signed von Mises differences from FEM on the two cuts. The largest underestimates in blue are concentrated near the ends of the opening.

   Pointwise difference of two von Mises scalars in MPa. Blue indicates
   an underestimate relative to FEM, red an overestimate. Each label
   gives the largest absolute difference in that window. The common
   scale deliberately keeps the small THB differences pale.

**Hold the physical position fixed.** Read all fields at the largest
FEM sample in each window. The points in millimetres are
(31.80, −19.4705, 31.00) and (31.85, −14, 30.75). For example,
the first adaptive ring reads 15.24 MPa at its own station and
14.70 MPa at the FEM station. Comparing only the two highest values
would hide the spatial difference.

.. list-table:: Von Mises stress at those two FEM stations
   :header-rows: 1
   :widths: 40 18 21 21

   * - Displacement field
     - Free DOFs
     - First (MPa)
     - Second (MPa)
   * - FEM with local P3
     - 995,340
     - 15.22
     - 14.77
   * - Fitted rational, native degrees
     - 16,881
     - 3.37
     - 1.24
   * - Fitted rational, enriched
     - 29,112
     - 6.38
     - 3.22
   * - Fitted polynomial Q2
     - 8,625
     - 6.04
     - 3.19
   * - Uniform physical C¹
     - 14,316
     - 5.33
     - 5.03
   * - Adaptive physical C¹ THB
     - 80,469
     - 14.70
     - 14.84

These are local diagnostics on a raster, close to the wall. The FEM
convergence checks below apply to separate offset profiles. They do
not establish the exact stress at these two raster points.

The :ref:`portable figure data <replot-fields>` preserve the original
sampling positions and the two traces separately.

The fitted IGA rows replay the
`rational experiments <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/blockers/2026-12-15-crossed-load-residual.md#assembled-rational-trial>`_.
Both use the CAD denominators, selective derivative matching and a
traction penalty. The first uses native degrees and volume order 8.
The second raises each degree to at least two and uses order 12.
The fitted polynomial Q2 run uses order 16 and exact selective joins.
The uniform immersed run uses order 12 and adaptive THB uses order 16.
The comparison illustrates specific failures and remedies on one
solid. Degree, integration, continuity and budget all vary. It cannot
establish an intrinsic ranking of FEM, IGA and immersed methods.

.. _field-after-thb:

The same tips after THB
~~~~~~~~~~~~~~~~~~~~~~~~

.. figure:: images/field-thb.png
   :class: atlas field-comparison
   :alt: Four views of the two ends of the opening. The uniform physical field spreads the stress. Transverse and adaptive THB resolve the thin layers seen in the FEM.

   Each column follows a fixed 5 mm window. The numbers next to the
   method names count free displacement components. Green numbers give
   the maximum sampled von Mises stress in MPa **inside that window**.
   A ring at the frame edge can mean the coarse field peaks elsewhere.

Follow the right tip of the first cut. The brightest region of the
uniform field sits above the nose. Both hierarchies concentrate it
near the nose. They start from the physical grid and preserve C¹.
The `transverse hierarchy <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/physical-thb.md>`_
targets concave swept walls. The automatic hierarchy also marks cells
by their contribution to the equilibrium indicator. Neither uses FEM
to place refinements. The geometric and mechanical criteria differ,
so the larger space need not win on every profile.

The whole-solid reference uses quadratic tetrahedra with local cubic
enrichment. Its 995,340 free displacement components were independent of
the THB marking. Compare 2,224 paired stations on each profile, 0.5 mm
inside the wall. The two numbers in a column correspond to y = −19.4705
and −14 mm, in that order. The relative discrete L² difference uses the
FEM profile norm as denominator.

.. list-table:: Published two-section checks and original calculation times
   :header-rows: 1
   :widths: 23 14 12 18 17 16

   * - Space
     - Free DOFs
     - Time (s)
     - Peak (MPa)
     - Profile L²
     - Peak distance (mm)
   * - Uniform physical C¹
     - 14,316
     - 31.98
     - 5.971 / 5.758
     - 47.94% / 48.78%
     - 2.81 / 39.38
   * - Transverse physical C¹ THB
     - 65,970
     - 288.39
     - 6.562 / 6.444
     - 0.500% / 0.586%
     - 0 / 0
   * - Adaptive physical C¹ THB
     - 80,469
     - 767.53
     - 6.555 / 6.454
     - 0.676% / 0.659%
     - 0.207 / 0.052
   * - FEM with local P3
     - 995,340
     - 105.78
     - 6.593 / 6.472
     - Reference
     - Reference

The coarse field selected the opposite tip on the second profile.
The adaptive field located the same tip as the FEM on both profiles.
All three physical spline fields are C¹. Their different errors show why the
continuity test and the resolution test must be separate.

The `original timings <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/adaptive-grid.md>`_
include assembly and solution. The adaptive run included four pilots
and a final solve. FEM timing excludes meshing. Later
`schedule measurements <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/thb-schedule.md>`_
use different work budgets. These are historical observations, with
no equal-cost ranking. The THB run reached its depth limit. The
`FEM refinement record <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/crossed-localization.md>`_
leaves the first 1 mm peak location and the global maximum unresolved.
A sharp re-entrant material edge can have a real stress singularity even
when every geometric map is regular.

.. _chart-thb-trial:

What happens if we refine the fitted charts instead?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

THB describes how basis functions on several levels are combined.
It does not specify *where* they live. A physical hierarchy refines
one field that crosses chart boundaries. A hierarchy built separately
on each chart can improve resolution inside it while leaving the
same artificial join in place.

.. figure:: images/field-pilots.png
   :class: atlas field-comparison
   :alt: Diagnostic only. Two fitted polynomial pilot states between FEM and immersed THB put the largest raster value on the opposite tip. Both pilots miss the residual target.

   **Diagnostic only.** Rows two and three show trial vectors before
   iterative correction. Both miss the fitted residual target. Rings
   mark each window's largest sample. The FEM and immersed rows repeat
   the same fields as above. All plots use identical material positions.

The two middle rows hold the fitted polynomial degree and volume order
(six) fixed. The first uses one Q2 element per initial cell. The
`chart-local hierarchy <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/local-thb-q2.md>`_
starts with two spans per direction and admits fine functions at
four spans per direction. It uses simple knots inside each chart,
with C⁰ across the 622 original cells. Its focus is the midpoint
of the observation windows. This trial uses neither the physical
residual marker nor the automatic interchart C¹ constraints.
The fitted rational trials above have no equivalent THB replay here.

.. warning::

   Both fitted pilots are **unaccepted**. The relative projected
   residuals of the direct initial vectors were 2.06 × 10⁻¹¹
   (20,703 free components) and 1.76 × 10⁻¹⁰ (80,472 free components).
   The required limit is 10⁻¹². Neither vector is a returned solution.
   The `replay record <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/field-contract/README.md#chart-local-diagnostics>`_
   separates these checks from the subsequent iteration history.

Look first at the two rings in the third row. Both remain on the left,
even though the field has only three more free components than the
immersed THB space. Next look away from the cuts, at the internal face
in section 5. On its 192 by 192 grid the largest sampled stress of the
refined pilot is about 61,153 MPa on A and 4.82 MPa on B. These are
separate extrema. This diagnostic explains why adding functions within
each chart does not by itself enforce the missing gradient equations.
The differing spaces, quadrature and failed residual checks preclude
a comparison of converged accuracy at equal cost.

7. What would qualify a general fitted alternative?
-----------------------------------------------------

The following is a **proposed qualification sequence**. Only the
restricted fitted spaces described above are currently available.
The objective is a useful physical C¹ field wherever the geometry and
the approximation permit it. Counting successful matrix inversions or
maximizing the number of constraints alone would miss the failure.

#. **Preserve the solid.** Audit material coverage, orientation, named
   boundaries and regularity separately. Reconcile T-junctions by exact
   temporary restrictions. A different analysis partition needs its
   own proof of coverage and matching exterior traces.
#. **Build a complete field locally.** Start with the actual degrees
   and weights or prove containment of the physical coordinates in
   a smaller space. Before clamping, test translations, infinitesimal
   rotations and uniform strain. After enforcing collapsed traces and
   all joins, repeat those checks on the assembled space. Add bending
   tests to expose loss of non-affine modes.
#. **Prove integrability per active function.** Treat a collapsed
   physical point as one displacement. Verify the remaining rational
   gradients against the certified local determinant bounds. Compare
   stiffness and load sensitivity to quadrature separately.
#. **Derive physical C¹ equations on each smooth bonded subface.**
   Use the oriented map identities in section 4. Enrich deficient
   transverse traces on both neighbours where possible. Check the
   *combined* rank, edge and vertex compatibility, support constraints
   and retention of modes. Record each C⁰ exception and its reason.
#. **Test local mechanics.** Compare opposite raw stress tensors and
   tractions, free-surface tractions and reactions. Approach compressed
   seams from both sides. Vary order at fixed space, then refine at
   controlled order. Compare independent loads, the analytical shaft
   and the two offset profiles. Keep unresolved observables explicit.

One candidate identity avoids dividing by a vanishing determinant on
the face. On a regular open subface let
:math:`D_a=\det J_a` and
:math:`G_a=\operatorname{cof}(J_a)\nabla_\xi\widehat u_a` for one
component. With a shared value trace, require

.. math::

   D_B G_A - D_A G_B = 0 .

Transport both sides to common face coordinates. For rational maps
and fields with known positive denominators, clear those denominators
and equate Bernstein coefficients. For fixed charts this gives linear
conditions on displacement coefficients. It is an exact way to **state**
the gradient condition. It gives no extra modes, no stability proof
and no information where both determinants vanish. Singular limits
still require a separate argument. The variable-speed example explains
why the trace space must be designed before eliminating those rows.

**Decision for a reader of a result.** Record the solid revision,
actual displacement basis, interface rule, singularity treatment,
quadrature, support extension, free DOFs and stopping reason. Say
which observable the evidence supports. A change of basis or of the
automatic selection rule changes the numerical method, even if the
model file and solver name are unchanged.
