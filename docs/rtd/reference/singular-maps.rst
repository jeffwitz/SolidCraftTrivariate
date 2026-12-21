Singular maps and certified Rust elasticity
============================================

Scope
-----

This appendix covers the **polynomial Rust solver**. It is not an
alternative certification rule for a compiled straight sweep or a shared
crossing. Those constructors require :ref:`regular-span-certificate`.
Here the starting point is a different body with a declared boundary
zero. Its volume stiffness requires a proof for the actual constrained
field. Interior invertibility, finite energy and local stress accuracy
are separate questions.

``certified-polynomial-q2-c0`` uses three displacement components and
27 scalar nodal slots per temporary cell. The native NURBS degree and
weights are independent of this polynomial field. The certificate is
specific to the **volume stiffness** of this space. For intuition see
:doc:`../explanation/singular-maps`. For a refusal see
:doc:`../how-to/diagnose-singular`.

#. **Solid.** The constructor must establish coverage, injectivity,
   orientation, interface agreement and shell closure. A boundary rank
   loss alone does not violate the
   `CAD decision <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/decisions/2026-11-30-cad-first-singular-geometry.md>`_.
#. **Map.** ``NurbsBody::certified_spans`` derives a temporary partition
   using exact oriented interface restrictions. Classification requires
   no loads. Only descendants meeting a singular set inherit it.
#. **Field.** The solver identifies the nine trace nodes of each paired
   Q2 face by parameter correspondence. It also ties collapsed traces
   where required. Integration sectors introduce no field coefficients.
#. **Numerics.** The automatic rule follows the certificate. Quadrature
   convergence, support constraints, conditioning and solution accuracy
   require separate checks. Display samples have no role in the proof.

.. figure:: ../_static/atlas/classes.svg
   :class: atlas
   :alt: Six local maps with orange marks for zero sets on the parameter cube. Poles map a whole edge to a point.

   Read these as parameter cubes. The last cube shows one possible mixed configuration. Linear and quadratic poles look alike until the order of vanishing is measured.

Exact geometry test
-------------------

Write :math:`H=(WX,W)` for the four homogeneous components on a span.
Positive Bernstein weights bound :math:`W` above and away from zero.

.. math::

   J=DX,\qquad D=\det J=\frac{N}{W^4},\qquad
   N=\det(H_u,H_v,H_w,H).

Bernstein basis functions are nonnegative and sum to one [JRG13]_.
The numerator is computed exactly on the stored data. Positive coefficients
suffice for strict positivity. One negative coefficient alone does **not**
prove a fold. A negative evaluated determinant proves local reversal.
An exhausted proof budget is inconclusive. The simple-rail proof allows
six successive binary splits with cycling axes. These proof leaves do
not become persistent parents.

For a simple rail let :math:`s,t` be inward transverse distances.
On a proof leaf, the coefficients of :math:`N` and :math:`s+t` in the
same degree vanish precisely along the rail. All others must be positive.
The extreme ratios of corresponding positive coefficients bound their
polynomial ratio everywhere off the rail. Including weights and affine
rescaling gives :math:`0<c(s+t)\le D\le C(s+t)` there. On the rail
the two inward derivatives are positive. Rank below two would make
every cofactor zero and hence every first determinant derivative zero.
The rank on this simple rail is therefore two.

.. figure:: ../_static/atlas/fold.svg
   :class: atlas
   :alt: Horizontal coordinate lines for a regular map, a map with zero speed at the left boundary, and a reversing map.

   The right section doubles back for u below ¼. The orange strip has two preimages in its interior. In the middle section the map remains one-to-one, although the entire left boundary has zero transverse speed. These are geometry examples, not automatic solver admissions.

From a certificate to an integration rule
------------------------------------------

For a scalar basis function define :math:`g_i=\operatorname{cof}(J)
\nabla_\xi\widehat N_i`. In the interior the physical gradient is
:math:`g_i/D`. With bounded elastic moduli the absolute value of each
entry of the strain bilinear form, including measure, is bounded by

.. math::

   C_{\rm mat}\frac{\|g_i\|\,\|g_j\|}{D}.

The cofactors and all polynomial parameter gradients are bounded.
This gives a sufficient reciprocal-determinant test. A failed upper
bound alone is not a divergence proof [TJ11]_. In the table,
:math:`\asymp` denotes two positive bounding constants on the cell.

.. list-table::
   :header-rows: 1
   :widths: 23 37 40

   * - MapClass
     - Certified geometry
     - Field and automatic integration
   * - ``Regular``
     - Strictly positive lower bound.
     - Ordinary C⁰ coupling and tensor Gauss.
   * - ``SimpleEdges``
     - One or several parallel rails. Locally :math:`D\asymp s+t`.
     - Transverse Duffy at each affected corner. Separate opposite
       corners for integration only.
   * - ``SimpleVertex``
     - One isolated corner, :math:`D\asymp s+t+u`.
     - Three pyramids, ordered by largest distance. The map
       :math:`(r,ra,rb)` has measure factor :math:`r^2`,
       leaving an :math:`O(r)` bound.
   * - ``SimplePole``
     - One edge maps to a point, :math:`D\asymp s+t`.
     - Tie its trace for a single physical displacement. Transverse Duffy.
   * - ``QuadraticPole``
     - One collapsed edge, :math:`D\asymp(s+t)^2`.
     - Tie before applying the inverse map. Transverse Duffy after
       the cancellation below.
   * - ``Sectors``
     - Selected mixed boundary zeros, including some meeting rails.
       No collapsed rail in this fallback.
     - Integrate using the certified corner powers and permutations.

.. figure:: ../_static/atlas/duffy.svg
   :class: atlas
   :alt: A square split along its diagonal with quadrature points concentrated near the singular corner.

   An edge viewed in transverse section. Each radial line starts at the same corner. The two triangular maps cover the square up to their common diagonal. The axial coordinate is unchanged.

Two rail integrals that behave differently
-------------------------------------------

**Worked rail.** Take :math:`X(s,t,z)=(s,t(s+t),z)` on the unit cube.
The map is increasing in t away from the single transverse corner,
and :math:`D=s+2t`. The test function :math:`\widehat N=t` has
:math:`\partial_y N=1/(s+2t)`. Its gradient is unbounded, yet the
energy integral in a transverse square is finite. Split along the
diagonal. On the first triangle :math:`(s,t)=(r,ra)` the Jacobian
of this new change of variables is r. The transformed reciprocal is
:math:`1/(1+2a)`. On the other triangle use :math:`(ra,r)` to
obtain :math:`1/(a+2)`. Both are bounded.

**Counterexample.** For :math:`X(s,t,z)=(s,st,z)` a whole face
collapses to a line. Now :math:`D=s` and the same function has a
derivative :math:`1/s`. Its energy contains
:math:`\int_0^1 ds/s`, which diverges. Every finite interior Gauss
rule returns finite numbers. Even prescribing a high order cannot
make that function admissible.

Read `Takacs and Jüttler on existence of stiffness integrals
<https://doi.org/10.1016/j.cma.2011.08.023>`_ before
`Duffy on singular quadrature <https://doi.org/10.1137/0719090>`_.
First show the integral exists, then test convergence of the rule.

A pole changes the space
------------------------

The homogeneous controls of the edge must project to one point by exact
cross multiplication. For a quadratic pole the numerator coefficients
with transverse index sum below two vanish and the others are positive.
Let :math:`u` run along the edge. Identifying its three nodal values per
component makes the Q2 trace constant. For each resulting basis function,
both :math:`\partial_u\widehat N_i` and :math:`X_u` vanish on the edge
and are :math:`O(s+t)` nearby. In

.. math::

   g_i=(X_s\times X_t)\partial_u\widehat N_i
      +(X_t\times X_u)\partial_s\widehat N_i
      +(X_u\times X_s)\partial_t\widehat N_i

every term contains one such factor. The product in the stiffness
bound cancels the quadratic denominator. Keeping independent edge
coefficients can destroy this cancellation. A noncollapsed double
zero cannot use this argument.

.. figure:: ../_static/atlas/pole.svg
   :class: atlas
   :alt: Three interpolation nodes become one physical point and receive one displacement per component.

   Schematic transverse collapse. Three parameter nodes on one edge occupy one physical location. Tying the trace changes the admissible functions before integration.

Mixed corners
-------------

For the fallback, the numerator net must be nonnegative. Divide the
cube into eight corner boxes. A positive corner coefficient suffices
on its box. Otherwise, each positive inward coefficient of index
:math:`e` provides a lower bound proportional to :math:`x^e` because
the opposite Bernstein factors are bounded away from zero.
For each corner try :math:`p_i\in\{1,2\}`. In each of six axis orders use

.. math::

   x_i=y_i^{p_i}/2,\quad (y_1,y_2,y_3)=(r,rs,rst),\quad
   \left|\det\frac{\partial x}{\partial(r,s,t)}\right|
   =r^2s\prod_i\frac{p_i y_i^{p_i-1}}2.

.. figure:: ../_static/atlas/sectors.svg
   :class: atlas
   :alt: A corner box is split into three pyramids. A diagonal on the far face splits one pyramid into two tetrahedral sectors.

   In the intermediate y coordinates, select the largest distance and order the remaining two. The six resulting sectors precede the axis powers in the formula above.

One positive coefficient per order must satisfy, for every suffix
:math:`S` of that order,

.. math::

   \sum_{i\in S}p_i e_i < \sum_{i\in S}p_i.

Indeed the powers of :math:`r,s,t` in the transformed reciprocal bound
are the three suffix sums of :math:`p_i(1-e_i)` minus one. The integer
test makes each nonnegative. A missing witness leaves this route
unproved. Ordered sectors are a general technique [Heinrich08]_.
The particular exponent search and inequalities are the kernel's
`implementation contract <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/certified-native-rail-preparation.md>`_.

Evidence and limits
-------------------

.. figure:: ../_static/atlas/study.svg
   :class: atlas
   :alt: Axial section with floor, lip detail, support and traction.

   Geometry and loading of the S5.6 filleted witness. Only the lip detail is enlarged. Traction arrows show its projection into the section.

The `S5.6 comparison <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/s56-singular-rust/README.md>`_
uses five parents, thirteen temporary cells and eight simple rails on
the filleted pocket. Two distinct comparisons matter.

* **Integration sensitivity.** For the full SciPy matrix in Bernstein
  coordinates, relative Frobenius differences from Duffy q16 were
  0.031078 (tensor q8), 0.014847 (tensor q12), 0.0000011533 (Duffy q8)
  and :math:`2.2836\,10^{-9}` (Duffy q12). The denominator is a numerical
  reference. Equal order per direction need not mean equal point counts.
* **Implementation agreement.** At q16 the full stiffness discrepancy
  was :math:`6.04\,10^{-15}` after mapping Bernstein coefficients
  :math:`b` to nodal values :math:`d=Pb` and comparing
  :math:`P^T K_{\rm Rust}P` with :math:`K_{\rm SciPy}`.
  Agreement at fixed space and rule cannot estimate continuum error.

.. figure:: ../_static/atlas/sensitivity.svg
   :class: atlas
   :alt: Logarithmic stiffness differences decrease from 0.031078 at tensor q8 to 2.2836 times ten to the minus nine at Duffy q12.

   Recorded SciPy matrices for the opening fillet. Each decade spans the same distance. The left edge is a plotting limit, not zero error. Source: S5.6 comparison above.

A constant traction uses the surface factor :math:`\|X_s\times X_t\|`.
The separate boundary checks concern the named planar faces. Stress
comparisons use interior points. Do not extrapolate these checks to
arbitrary boundary loads or pointwise stresses on a singular locus.

.. container:: study-pair

   .. figure:: ../_static/atlas/magnitude.png
      :alt: Displacement grows from the clamped base to the top of the cut pocket.

      **Displacement magnitude** · 0 to 0.00064 mm

   .. figure:: ../_static/atlas/von_mises_mpa.png
      :alt: One-sided cell stresses near the lip and floor of the pocket.

      **Von Mises stress** · 0 to 5.5 MPa

.. container:: study-note

   Rust q16, S5.6 archive. The plane y = 5 mm reveals the pocket floor
   on the undeformed grid. Color runs from dark green to orange over
   0–0.00064 mm and 0–5.5 MPa respectively. The left view interpolates
   point magnitudes. The right view preserves each display cell's stress.
   The grid shows visualization subdivisions, not displacement unknowns.

The `paired FEM checks <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/geometry-plan/README.md>`_
use alternative maps of the same prism. The tetrahedral references
have 600, 3,888 and 12,168 free displacement DOFs. The
`cap sweep <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/cap-plan/README.md>`_
tests mixed zeros on actual edits. A certified span count is not a count
of completed solves. Consult the
`classifier <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/nurbs_body/map_class.rs>`_
and `quadrature rules <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/extracted_space/quadrature.rs>`_
for executable details.

Further reading
---------------

.. [JRG13] A. Johnen, J.-F. Remacle, C. Geuzaine (2013).
   `Geometrical validity of curvilinear finite elements
   <https://doi.org/10.1016/j.jcp.2012.08.051>`_. Bernstein bounds on Jacobians.
.. [Heinrich08] G. Heinrich (2008).
   `Sector decomposition <https://arxiv.org/abs/0803.4177>`_.
   General factorization of overlapping singularities, in another application.

For other radial powers see S. E. Mousavi and N. Sukumar,
`Generalized Duffy transformation for integrating vertex singularities
<https://doi.org/10.1007/s00466-009-0424-1>`_. This is methodological
background. The implemented rules are the ones listed above.
