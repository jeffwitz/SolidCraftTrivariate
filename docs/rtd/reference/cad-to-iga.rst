From CAD volumes to an IGA field
=================================

**The C5 solver uses a fitted displacement field.** It integrates on
exact restrictions of the saved CAD volumes. The geometry is rational;
the displacement uses a separate, affine-corrected quadratic THB basis.
Read the :doc:`pressure lesson <../tutorials/shared-study>` alongside
this derivation to see how to verify both choices in a saved result.

.. figure:: images/c5-extraction.png
   :class: plate
   :alt: The same through wall, lateral wall and blind floor with parent boundaries at left and extracted span edges at right.

   **One revision, two views.** Left: boundaries between saved parents
   or design surfaces. Right: nonempty knot spans of those parents. The
   intersection in red has not moved. Look at a long strip of the blind
   wall: several integration cells can belong to a single CAD volume.

.. rubric:: What is shared in isogeometric analysis (IGA)?
   :name: what-is-shared-in-isogeometric-analysis-iga

In **classical isoparametric IGA**, the same spline functions, including
any rational weights, represent geometry and displacement. Replace the
control positions by displacement coefficients and you have the field.
The two sets of coefficients are different; the basis is the same.

**Sharing the CAD volume** answers a different question. Let F map a
parameter point ξ into the material at x = F(ξ). A fitted solver can use
that map exactly while choosing other functions of ξ for displacement.
For a macro with geometry functions :math:`R_a`, controls :math:`P_a`
and displacement functions :math:`N_i`, compare

.. math::

   F(\xi)=\sum_a R_a(\xi)P_a, \qquad
   u_h(F(\xi))=\sum_i N_i(\xi)d_i.

The first equation fixes the material point. The solver determines the
coefficients in the second. In the isoparametric case :math:`N_i=R_i`.
For C5 the second expression uses the corrected field of section 4;
it can refine even when every :math:`R_a` and :math:`P_a` stays fixed.

.. rubric:: Identify the field before interpreting a result

* **Shared crossing** (``recipe_fitted_thb`` in ``fitted.json``). The
  quadratic field is continuous across macro faces (C⁰). Its physical
  slopes need not match. See the worked example in section 7.
* **Straight sweep** (``recipe_rational_axial_c1`` in ``result.json``).
  On an admitted :doc:`straight sweep <certified-sweeps>` the section
  and axial basis use span coordinates. The product structure allows
  physical slopes to match along compatible runs.

Both routes check the :ref:`shape of every extracted cell
<regular-span-certificate>` before using it. “THB” describes hierarchical
spline refinement. “C¹” describes continuity. Neither identifies where
the basis lives. Check the :doc:`field identifier
<../how-to/check-field-contract>` and the :doc:`revision <shared-volume>`.

.. contents:: Reading path
   :local:
   :depth: 2

**Why can an invisible partition leave a line in a stress plot?**
Displacement values can agree along a join while their derivatives
and thus stresses differ. The examples below use small-strain, static,
homogeneous linear elasticity in mm, N and MPa.

Read sections 1–3 with a pencil. At the end you should be able to take
a partial interface and say which regions touch, in which direction,
and what a determinant certificate establishes. In 4–6 follow one basis
function through a change of coordinates, a join and the span checks.
Use sections 7–8 to check a study, and section 9 for further reading.

1. Begin with the weak form
----------------------------

Call the open material domain :math:`\Omega`. Let :math:`\Gamma_D`
be clamped and let :math:`\Gamma_N` carry a prescribed traction
:math:`\bar t`. The remaining exterior is free. For zero body force,
seek :math:`u` in the vector space of square-integrable displacements
with square-integrable first weak derivatives and zero trace on the clamp.
For every test function :math:`v` in that space,

.. math::

   \varepsilon(u)=\tfrac12(\nabla u+\nabla u^T),\qquad
   \sigma(u)=2\mu\varepsilon(u)+\lambda\,\mathrm{tr}(\varepsilon(u))I,

.. math::

   a(u,v)=\int_\Omega \varepsilon(v):\sigma(u)\,dV
   =\int_{\Gamma_N} v\cdot\bar t\,dA=\ell(v).

The Lamé constants are :math:`\mu=E/[2(1+\nu)]` and
:math:`\lambda=E\nu/[(1+\nu)(1-2\nu)]`. The shear entries above are
tensor strains. A matrix implementation using engineering shear stores
twice those strains. Mixing conventions changes the energy even with
perfect interface matching.

On C5 the solver evaluates the left integral **inside the saved solid**.
Every quadrature point starts in a unit cube and reaches the material
through a certified CAD map. Its determinant scales the integration
weight. Its inverse transpose converts the derivatives of the fitted
functions to physical gradients. A collapsed direction would break that
step. This is why the :doc:`cell shape <../explanation/regular-maps>`
matters even when the visible surface looks perfect.

The right integral uses only the loaded parts of the boundary. Refining
the displacement need not change either the material or the load area.

.. list-table:: Four objects to keep distinct
   :header-rows: 1
   :widths: 23 38 39

   * - Object
     - Owns
     - What happens when it changes
   * - Native parents
     - Material maps, neighbours, boundary identities
     - A new partition needs new coverage and trace checks.
   * - Approximation space
     - Coefficients, supports, degree, continuity, linear constraints
     - Changing this space changes the admissible displacements.
   * - Integration domains
     - Restrictions, sectors, quadrature panels and weights
     - Splitting a panel alone adds no unknown. An integrated support test can indirectly change their selection.
   * - Output mesh
     - Sample positions and interpolation for viewing
     - More points can expose a peak between samples. They cannot improve equilibrium.

2. A geometric contract is usable evidence
-------------------------------------------

A volume is more useful than a function that returns a point. Its
**contract** specifies the domain on which a statement holds, the
correspondence to neighbouring material, how the statement was established,
the admissible error, and what the next operation may infer from it.
Some evidence is retained as controls, regions and lineage. Other evidence,
such as a bound on a determinant after restriction, is recomputed from
those data. There is no single flag meaning “safe for all analysis”.

What a parent promises
~~~~~~~~~~~~~~~~~~~~~~

For a tensor basis :math:`B_i` and positive weights :math:`w_i`,
write the homogeneous map and its projection as

.. math::

   H(\xi)=\sum_i B_i(\xi)(w_iP_i,w_i)=(A(\xi),W(\xi)),\qquad
   X(\xi)=A(\xi)/W(\xi).

The parameter box, degrees, knot vectors and homogeneous controls fix
the map, including its **speed** along the material. Multiplying all four
components by the same nonzero constant leaves the projection unchanged.
Changing one control weight generally changes the shape. Preserving a
boundary set alone need not preserve its speed or the interior map.

* **Material.** The constructor must justify coverage of the intended
  material, injectivity in the interior, orientation, disjoint interiors
  of different charts and closure of the exterior. Two locally regular
  volumes can overlap. A test of their individual Jacobians misses this.
* **Incidence.** Every face portion must have a role. An internal region
  has a partner and an oriented correspondence. An external region carries
  a design identity. At a T-junction the partners cover disjoint interiors
  of subregions. Measure the union and check overlap, since equal total
  area alone could hide a gap and a duplicated piece.
* **Map quality.** On the two shared examples certify strict orientation
  and bounded distortion of each extracted map. A positive determinant
  alone does not bound its condition number. See :ref:`regular-span-certificate`.
* **Use.** A load needs an exterior region and an area map. A fitted
  gradient needs a derivative transformation. The two requests consume
  different parts of the evidence. Neither follows from a plausible
  tessellation.

What “exact” means
~~~~~~~~~~~~~~~~~~

Coordinates entering through the quantized input path lie on a 1 nm grid.
Exact arithmetic refers to those inputs. Rational restriction, insertion
of knots and degree elevation in homogeneous coordinates preserve the
function on the stated domain. An approximation to an ideal construction
requires an explicit bound over its full domain, with a default envelope
of 1 μm. This bound concerns geometry. It gives no corresponding bound
on a derivative, a stress or a chain of successive approximations.
A fitted numerical evaluator subsequently uses floating point.

For instance, an approximate intersection curve can deviate from the ideal
curve within its budget. The two sides of the reconstructed interface
still need **one compatible trace**. Independent approximations on either
side each meeting the budget could leave a gap. A certified approximation
therefore differs from accepting a point cloud because it looks close.
Read :doc:`exact-arithmetic` and :doc:`proof-contract` for the obligations
at construction time.

How the contract drives decisions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 31 37 32

   * - Evidence on this revision
     - Action for the applicable profile
     - If evidence is missing
   * - Paired subfaces and oriented affine parameter correspondence
     - Transport cuts into a common temporary partition.
     - Do not infer adjacency from nearest points.
   * - Exterior lineage and complete selected regions
     - Sum the mapped surface integrals once per region.
     - Reject ambiguous selection. Re-resolve after an edit.
   * - Positive weights, positive determinant and bounded distortion over every closed span
     - Use those same certified maps for the fitted integrals.
     - Refuse the shared candidate. Distinguish a proven violation from an incomplete proof.
   * - Compatible transverse derivatives on an entire regular join
     - Constrain a fitted first derivative where the trace space permits.
     - Keep the value match in the selective fitted construction.
   * - A saved crossing with the certified maps and named load regions
     - Check the fitted field, its oriented traces and affine reproduction.
     - Refuse a missing or inconsistent revision. Never infer one from a skin.

Changing a load on the same body can preserve geometric evidence. A radius
edit is different: even with identical connectivity, restrictions, normals
and determinant bounds can change. Check :doc:`what the worker can reuse
<../explanation/round-and-reuse>` before reassembling. A separate
:doc:`physical grid <physical-splines>` needs its own support checks.

3. Follow a T-junction through conformation
-------------------------------------------

Let a face of A have coordinates :math:`(s,t)\in[0,1]^2`. On the lower
part, :math:`0\le t\le 2/5`, suppose B uses
:math:`(p,q)=(1-5t/2,s)`. C covers the rest. A knot on B at
:math:`p=1/4` arrives at :math:`t=3/10` on A. The endpoints go to
:math:`2/5` and zero in reverse order. Copying the number 1/4 to A
would pair different material points. The tangential scale also enters
a change of variables for an area integral.

.. figure:: ../_static/kernel-figures/exact-interface.svg
   :figclass: kernel-figure
   :alt: Differently partitioned parent faces and their oriented common comparison grid.

   A common grid permits coefficient comparisons. Only the subregions
   actually paired by the interface participate.

Restrict both traces to each common rectangle and pull B back by the
declared correspondence :math:`\phi`. Positive denominators allow a
polynomial identity test for every Cartesian component :math:`k`,

.. math::

   A_{A,k}(W_B\circ\phi)-(A_{B,k}\circ\phi)W_A=0.

Form the products in compatible Bernstein degrees. Zero coefficients on
every rectangle prove agreement everywhere there. Equal positions do not
establish equality of the rational *basis functions*. Directly identifying
rational coefficients also needs compatible trace spaces and weights.

The conforming view starts with knot positions, region endpoints and
boundary cuts. Transport the cuts in both directions until every incident
face agrees. Restrict each parent on the resulting intervals, preserve its
source coordinates, and pair the derived faces with their orientation.
A cut can reach a remote parent through this process. Apply a budget to the
derived representation. Exhaustion means the requested representation was
not obtained within budget. A later design edit starts again from the parents.

For a polynomial Q2 trace on each derived face, match its nine tensor nodes
under the correspondence. A biquadratic polynomial vanishing at all nine
nodes is identically zero. This argument relies on the aligned affine
parameters. For a physical spline there are no such face unknowns to merge.
The same restrictions remain useful for integration, coverage and
diagnostics. See :doc:`exact-interfaces` and :doc:`persistent-volumes`.


4. Where a fitted displacement loses accuracy
---------------------------------------------

On a chart introduce scalar basis functions :math:`\widehat N_i`,
vector coefficients :math:`d_i` and :math:`J=DX` with parameter
derivatives in its columns. At a regular interior point,

.. math::

   u_h(X(\xi))=\sum_i \widehat N_i(\xi)d_i,\qquad
   \nabla_x N_i=J^{-T}\nabla_\xi\widehat N_i.

Consider a rigid infinitesimal rotation :math:`u(x)=\omega\times x`.
Its strain is exactly zero. If the discrete space contains constants and
all three coordinates of :math:`X`, it contains every affine displacement,
including that rotation. In an isoparametric space use the same rational
functions as the geometry and coefficients :math:`d_i=a+LP_i`.
Partition of unity gives :math:`u_h=a+LX`. This is a useful patch test
before any boundary constraints.

A polynomial Q2 field in the parameters generally cannot reproduce
:math:`A/W`. Even a field of the form :math:`v/W` with a quadratic
numerator needs the geometry numerators and denominator to lie in the
chosen numerator space for this particular proof. A quartic coordinate
numerator need not do so. Exact geometry, finite stiffness and affine
completeness are three different tests.

The :doc:`shared C5 field <../explanation/fitted-thb>` addresses this
specific defect. A physical displacement ``b + A x`` pulls back to
``b + A X(ξ)``. A plain quadratic interpolant would give only
``b + A I₂X(ξ)``. For that affine test the correction restores the
missing ``A (X − I₂X)``. Passing the test does not make the basis
isoparametric or guarantee accuracy at a notch.

The second issue is conditioning. Suppose a parameter derivative contains
an error of magnitude :math:`\delta` along a right singular vector of
:math:`J` with singular value :math:`s`. Its contribution to the
physical gradient has magnitude :math:`\delta/s`. A small displacement
error can therefore coexist with a large stress error near a compressed
chart. A better quadrature can integrate the energy of that erroneous
field more accurately while leaving the field space unchanged.

5. Recovering a derivative across a join
----------------------------------------

A one-dimensional experiment
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Take adjacent intervals of lengths :math:`h` and :math:`2h`, each
parameterized from zero to one in the same direction. Give both traces the
same displacement. If the two parameter slopes are both :math:`h`, the
physical slopes are 1 and 1/2. To obtain unit physical slope everywhere,
the second parameter derivative must double.

.. figure:: ../_static/atlas/gradient-loss.svg
   :class: atlas
   :alt: Adjacent intervals of unequal length. Matching local slopes creates a physical kink. Doubling the second parameter slope removes it.

   Vertical lines mark equal parameter increments. The two graphs share
   physical abscissae and an arbitrary displacement scale. Numbers in the
   plots denote physical slopes. Orange marks the same joining coordinate.

What generalizes to a face
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Value matching gives a conforming :math:`H^1` displacement on regular,
bonded patches. It gives the same tangential derivatives on a smooth
common trace wherever they exist. The derivative crossing the face can
still jump. On a regular join let :math:`a,b` be common tangents after
reorientation. Write the two **inward** coordinate vectors as

.. math::

   d_B=-r\,d_A+\alpha a+\beta b,\qquad r>0.

A single physical gradient acting on these vectors must satisfy the
same linear relation. With shared trace :math:`g(s,t)`, the two
parameter derivatives of a scalar component must obey

.. math::

   \partial_B u + r\,\partial_A u
        =\alpha\,\partial_s g+\beta\,\partial_t g.

The signs change if one coordinate is outward. With a constant positive
ratio and no tangential shear the right-hand side vanishes. For a nodal
quadratic on a unit interval the inward derivative at zero is
:math:`-3u_0+4u_{1/2}-u_1`. Enforce the resulting linear equation at
the nine trace nodes. Here its left-hand side is biquadratic, so those
nine conditions suffice on the entire face. Eliminate dependent
coefficients globally. A common edge may already carry constraints
from another face.

A sufficient geometric test compares the oriented homogeneous trace nets
in a common gauge. Normalize weights at a common corner. Subtract the
corner weight derivative times the normalized trace from each inward
homogeneous derivative. This removes a component parallel to the
homogeneous position, which projects to zero. A negative constant ratio
between the adjusted derivative nets proves the simple case above.
:doc:`edge-continuity` derives this construction in two dimensions.

If the transition has variable ratios or shear, multiplication by those
functions can take the equations outside the trace polynomial space.
Testing nine points then loses its proof. Forcing too many conditions can
also remove useful modes and impair approximation. This is why a selective
fitted construction can legitimately retain C⁰. For the relation to
analysis-suitable parameterizations read the work of
`Collin, Sangalli and Takacs <https://arxiv.org/abs/1509.07619>`_.
Their analysis concerns multipatch surfaces. It motivates caution about
approximation power in a volume, without proving a volume algorithm.

A conforming C⁰ field remains a valid choice for first-order elasticity
if it has finite energy. Its computed stress is generally discontinuous.
On a physical interface between dissimilar materials, even the exact
solution can have discontinuous strain. Equilibrium there requires
matching tractions on opposite sides in the absence of an interface load.
Requiring every stress component to agree would impose extra physics.

.. _regular-span-certificate:

6. Certify the maps used by the fitted field
---------------------------------------------

In section 4 the physical derivative required an inverse Jacobian.
Before assembly, certify that inverse on the **whole closed cube** of
every extracted span. For the shared crossing and the compiled straight
sweep this means positive weights, a strictly positive lower bound for
``det J`` and a proven upper bound of **50** for ``κ₂(J)``. Evaluate J
with respect to the local unit coordinates of the span, including on
its faces, edges and corners. At a join check each side separately.

Orientation
~~~~~~~~~~~~

With positive weights the denominator is bounded away from zero on a
closed span. Differentiating the homogeneous projection gives

.. math::

   D=\det J=\frac{N}{W^4},\qquad N=\det(H_u,H_v,H_w,H).

To see the power four, subtract the last column times the appropriate
weight derivative divided by :math:`W` from each derivative column.
Their last components become zero and their first three components are
:math:`W X_i`. Expansion in the last row gives four powers of W.

On a Bernstein box every value of N lies between its smallest and largest
coefficients. All strictly positive suffices. A negative coefficient alone
does not prove a fold. A verified negative *value* proves local reversal.
Subdivision can tighten the range. If the proof stops with neither
conclusion, the result is indeterminate. Inserting a small positive
floor under the determinant would erase the distinction.

Distortion
~~~~~~~~~~~

.. figure:: ../_static/atlas/scale-and-shape.svg
   :class: atlas
   :alt: Half-size cube and slab with the same determinant, but condition numbers 1 and 64.

   B and C both have volume factor 1/8. The inverse of C multiplies the
   second component by 32 and divides the first by two. The determinant
   test alone would allow both. The condition test excludes C.

For an invertible, positively oriented J the spectral norm of its inverse
is the reciprocal of the smallest singular value. The Frobenius norm
bounds the spectral norm from above. Hence

.. math::

   \kappa_2(J)^2=\|J\|_2^2\,\|J^{-1}\|_2^2
   \leq \frac{\|J\|_F^2\,\|\operatorname{cof}J\|_F^2}{(\det J)^2}.

The `crossing certifier
<https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/exact/box_bounds.py>`_
encloses the derivative columns using rational Bernstein bounds. Their
cross products give the cofactor columns. It combines upper bounds for
the two squared norms with a strictly positive lower determinant bound.
The `straight sweep
<https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/exact/sweep.rs>`_
uses the planar block and axial step to bound the same norm product.
Both compare a **squared** upper bound with 2,500. The bound can exceed
the actual squared condition number: for an identity matrix this Frobenius
expression is 9 although the squared spectral condition number is 1.

An orthogonal prism admits a sharper test. Write ``J`` as a planar block
and an axial step h. Multiply the planar Gram matrix, planar determinant
and squared axial step by the same fourth power of the positive weight
polynomial. Call the results G, d and H. To test a condition limit k,
require positive d and the following three inequalities::

   k trace(G) <= (k² + 1) d
   k² G - H I is positive semidefinite
   k² H I - G is positive semidefinite

The first bounds the ratio of the two in-plane singular values. The last
two compare each with the axial step in both directions. In a common
Bernstein basis it suffices to check these convex conditions coefficient
by coefficient, with the mixed term still signed. The bound can be
conservative. A four-corner test alone is unsafe on a curved span:
a shear can have zero slope at both ends and a large slope inside.

How to read a certificate
~~~~~~~~~~~~~~~~~~~~~~~~~~

* A proof subdivision tightens the enclosure while retaining derivatives
  in the original span coordinates. It adds no geometric cells. A sampled
  maximum is a diagnostic, never a substitute for the upper bound.
* A zero at a single corner violates these two profiles. If a bound is
  inconclusive, the candidate is not certified either. That does not
  prove the design impossible or justify changing its connectivity.
* A passing bound says nothing about overlap between two different cells.
  Check section coverage, oriented interfaces and the shell separately.
  Then check the field and the integrals: a rational integrand generally
  needs a quadrature study even on an excellent map.

The :doc:`radius edit <../tutorials/crossing>` prints the upper bound
``upper_kappa`` on the ratio, not its square. Compare that number with
50. It is not a bound on the condition number of the assembled stiffness
matrix.

7. Read the fitted C5 study
----------------------------

Follow a point on the blind wall. The design name selects a portion of
a parent face. Span extraction identifies the adjacent curved hexahedron
and the parameter coordinates there. The displacement coefficients are
found through that macro's **field** connectivity. At a join use the
oriented trace to visit the adjacent macro. Neither the colour nor the
vertex number of a displayed triangle is used in this lookup.

.. figure:: images/c5-pressure-l0.png
   :class: plate
   :alt: At L0, a single field span per macro on the cut walls and the sampled stress on the same walls.

   The :doc:`pressure lesson <../tutorials/shared-study>` fixes the base
   and loads the flat top. Here we look at **unloaded** surfaces. A free
   surface has zero prescribed traction, not zero stress tensor. In-plane
   stresses can give a nonzero von Mises value. Colours saturate at 8 MPa.

The initial calculation uses 6,574 macros and **168,765 free displacement
components**. These are not three independent components at each CAD
control. Shared traces identify coefficients, the clamp removes some and
the affine correction in section 4 uses neighbouring data. To refine,
insert knots in the :doc:`local field <../explanation/fitted-thb>`.
A macro at level 3 contains 8 × 8 × 8 field spans. It still has **one**
map. Only part of the domain reaches that level.

To compare two saved studies, first match their revision, material,
load and clamp. Inspect ``fitted_level``, the achieved levels and the
quadrature order separately. The :doc:`receipt <shared-volume>` binds
outputs to inputs, not to an error bound. Check the following before
interpreting differences between contours.

8. A checklist for the next solid
-----------------------------------

#. **Material.** Record the intended and represented boundaries,
   approximation bounds, coverage evidence and region lineage. Compare
   total volume, boundary areas and load resultants independently where
   possible. Never let a display mesh decide which regions touch.
#. **Admissibility.** Match each extracted net to the certified map.
   Check the span domains and bounds in section 6. Inspect the constrained
   displacement space before assembly, independently of map quality.
#. **Kinematics.** Before clamping, test translation, rigid rotation and
   constant strain. Under an affine test check the physical gradient,
   not only displacement at nodes. Repeat on another partition of the
   same material. Inspect how scaling and frame orientation are handled.
#. **Quadrature.** Hold the field fixed. Compare stiffness or a collection
   of energies on prescribed vectors, then solution energy, traction
   residuals and stress tensors at common physical probes. Check for
   changes to the set of extended coefficients.
#. **Equilibrium.** Verify projected residual, applied and reaction
   resultants, work and, when rigid rotations are represented, the
   corresponding moment balance. For this linear, homogeneous clamp
   problem :math:`2U=d^Tf`. A good linear solve can still use a poor
   trial space.
#. **Interfaces.** At paired points compare displacement, the tensor and
   :math:`(\sigma_A-\sigma_B)n` using one common unit normal. Include
   approaches to corners and edges. Keep one-sided limits separate where
   the exact solution can jump. Avoid evaluating an unqualified inverse
   on a singularity.
#. **Accuracy.** Refine the approximation at sufficiently resolved
   quadrature. Compare integrated quantities and local observables on
   the same physical set. A sharp re-entrant material corner can have
   a genuine singular stress. Track averages over a specified physical
   radius or values at stated distances rather than declaring a maximum
   from the last sample.

For a conforming space with the same exact domain, load, bilinear form
and homogeneous essential conditions, Galerkin orthogonality gives

.. math::

   U-U_h=\tfrac12 a(u-u_h,u-u_h),\qquad
   \frac{\|u-u_h\|_a}{\|u\|_a}=\sqrt{1-U_h/U}.

Here U denotes strain energy, not displacement. Expand the square and
use :math:`a(u,u_h)=\ell(u_h)=a(u_h,u_h)`. This is useful if the
exact energy is available. Faceting the domain, changing the load or
appreciable quadrature error breaks the identity with the original
problem. For a case with a known solution continue to the
:doc:`analytical shaft <../tutorials/shaft>`. For a comparison of
field spaces on fixed charts see :doc:`continuity-experiments`.

9. Annotated reading sequence
--------------------------------

#. Start with `Hughes, Cottrell and Bazilevs
   <https://doi.org/10.1016/j.cma.2004.10.008>`_ for the isoparametric
   argument. Derive the rotation test in section 4 with the geometry
   weights, then remove them. Which identity fails?
#. Read `Borden et al. on Bézier extraction
   <https://doi.org/10.1002/nme.2968>`_ alongside :doc:`spline-fields`.
   Mark the difference between evaluating a spline in pieces and giving
   each piece independent coefficients.
#. Read `Johnen, Remacle and Geuzaine
   <https://doi.org/10.1016/j.jcp.2012.08.051>`_ on Bernstein validity
   checks. Return to section 6 and distinguish a local determinant
   certificate from proof of global material coverage.
#. For fitted continuity follow :doc:`edge-continuity` and the
   analysis-suitable interface reference in section 5. Try replacing
   the constant transverse ratio by a linear one and count the degree
   of the resulting constraint.

.. rubric:: If no fitted volume is available

The weak form in section 1 is unchanged. With a separate physical grid
(``physical_q2_c1``), the basis lives in space, not on the CAD maps.
**Integration decides which part of each support belongs to the solid.**
Only material contributes to stiffness; a void contributes nothing. The
loaded surface still needs its own area and identity. See the
:doc:`illustrated distinction <../explanation/immersion>` and the
:doc:`immersed formulation <physical-splines>`. This requires a verified
integration domain. It is not a general STEP solver or an automatic retry
of a refused edit.
