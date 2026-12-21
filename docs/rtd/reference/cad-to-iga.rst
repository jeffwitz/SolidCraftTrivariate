From CAD volumes to an IGA field
=================================

**For the shared C5 study, the displacement field is fitted to the CAD
volume. It is not immersed.** The solver integrates on the same rational
maps that supply the CAD boundary. It uses a different spline basis for
displacement. The distinction matters when interpreting “IGA” in a study.

.. rubric:: What is shared in isogeometric analysis (IGA)?
   :name: what-is-shared-in-isogeometric-analysis-iga

In **classical isoparametric IGA**, the same spline functions, including
any rational weights, represent geometry and displacement. Replace the
control positions by displacement coefficients and you have the field.
The two sets of coefficients are different; the basis is the same.

**Sharing the CAD volume** answers a different question. Let F map a
parameter point ξ into the material at x = F(ξ). A fitted solver can use
that map exactly while choosing other functions of ξ for displacement.
An immersed solver can integrate on the very same volume while evaluating
splines on a background grid at x. Neither fact alone establishes that
the displacement uses the CAD basis.

.. image:: images/revision.svg
   :alt: A saved revision branches to its exposed surfaces and its extracted interior spans. An edit returns to the definition, not the derived surfaces.

The solver takes the interior branch. The boundary branch locates the
surviving design surfaces, including the clamp and the loaded area.
A STEP file alone does not determine the volume branch.

.. rubric:: Two fitted examples and an immersed control
   :name: two-fitted-examples-and-an-immersed-control

Check ``field_basis`` in the saved result, then verify the :doc:`revision
and study records <shared-volume>`. “THB” describes hierarchical spline
refinement, not where the basis lives. “C¹” describes continuity, not
whether the geometry and field share a basis.

* **Shared crossing** (``recipe_fitted_thb`` in ``fitted.json``). On
  :doc:`C5 <../explanation/construction>` the dedicated profile uses an
  :doc:`affine-corrected quadratic THB field <../explanation/fitted-thb>`
  on the extracted curved hexahedra. This is a fitted spline analysis,
  not a copy of the CAD control lattice. Displacement is continuous
  (C⁰) across macro faces; physical slopes need not match. Refining
  this field changes neither the maps nor their design owners.
* **Straight sweep** (``recipe_rational_axial_c1`` in ``result.json``).
  On an admitted :doc:`straight sweep <certified-sweeps>` the section
  and axial basis functions use span coordinates. A product structure
  allows physical slopes to match along compatible runs.
* **Immersed grid** (``physical_q2_c1`` in ``result.json``). In the
  :doc:`immersed alternative <../explanation/immersion>` the Cartesian
  basis is evaluated in physical coordinates. The native maps still
  measure the material, but the field does not inherit their interfaces.
  This is the alternative derived in sections 7–9, not a required step
  in the fitted workflow.

For the earlier local stress failures and immersed comparisons see
:doc:`field-contract` and :doc:`atlas-protocol`. Distinguish the three
cases with the :doc:`result fields <../how-to/check-field-contract>`.
A field name alone is not evidence that the volume was shared.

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
function through a change of coordinates, a join and a singularity.
Sections 7–9 change the location of that function and derive a different
integration algorithm. Section 10 uses the same solid twice to separate
the effects of integration, representation and approximation. Section 11
provides checks to apply to an unfamiliar part.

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

There are three independent questions in this equation. **Where** is
material integrated? **Which** functions may do virtual work? **How**
are the two integrals evaluated? In a conventional isoparametric brick
the same element answers all three. Keeping the questions separate is
particularly useful when the element is a rational volume.

.. figure:: ../_static/atlas/material-partition.svg
   :class: atlas
   :alt: Three native regions meet at a T. A temporary partition continues two lines to the left. A background grid crosses the same material independently.

   Section of one solid. Orange marks artificial joins. The middle drawing
   extends two cuts through A. In the last drawing a physical spline can
   have support on A, B and C at once. The empty upper right remains void.

.. list-table:: Four partitions to keep distinct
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
* **Map quality.** A bound on the determinant may concern a closed span
  or only its interior with a specified boundary zero. Record the zero set,
  the order and which parameter directions collapse. A positive determinant
  alone does not bound the condition number independently of the map.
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
     - Automatic consequence
     - If evidence is missing
   * - Paired subfaces and oriented affine parameter correspondence
     - Transport cuts into a common temporary partition.
     - Do not infer adjacency from nearest points.
   * - Exterior lineage and complete selected regions
     - Sum the mapped surface integrals once per region.
     - Reject ambiguous selection. Re-resolve after an edit.
   * - Positive numerator bound or classified boundary zeros
     - Select ordinary or adapted integration for fitted gradients.
     - Report a reversal or an incomplete proof separately.
   * - Compatible transverse derivatives on an entire regular join
     - Constrain a fitted first derivative where the trace space permits.
     - Keep the value match in the selective fitted construction.
   * - Complete supporting plane and connected homogeneous material
     - Construct a frame and test the physical spline space.
     - Use another qualified formulation or report the missing condition.
   * - Numerically resolved support integrals
     - Extend coefficients with small material support.
     - Reject absent donors or failed equilibrium. This test is numerical.

The first rows use geometric evidence. The last row uses the current grid
and quadrature as well. A new load on the same body can reuse geometric
facts. Moving the clamp can rotate the entire grid. Changing a radius
invalidates affected restrictions, normals, determinant bounds and
support fractions even if every feature name survives.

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

6. When the Jacobian vanishes
------------------------------

Classify the geometry first
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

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

For a declared contact rail let :math:`s,t` measure inward distances.
Express N and :math:`s+t` in the same Bernstein degree. If they share
the zero coefficients along the rail and all other coefficients are
positive, the minimum and maximum ratios bound their ratio off the rail.
Include the bounds on W and the restriction scaling. This gives
:math:`c(s+t)\le D\le C(s+t)` with strictly positive constants.
The bound supplies an integration decision, not just a colour on a map.

.. figure:: ../_static/atlas/classes.svg
   :class: atlas
   :alt: Regular cells and boundary zero sets including edges, a vertex, collapsed edges and mixed configurations.

   A rail is a line of singular parameter points. At a pole the whole
   line represents one physical point. The location of a zero alone
   cannot distinguish the two pole orders.

Test all active functions
~~~~~~~~~~~~~~~~~~~~~~~~~

For a fitted scalar function set
:math:`g_i=\operatorname{cof}(J)\nabla_\xi\widehat N_i`.
Its physical gradient is :math:`g_i/D`. The volume measure returns
one factor D, so the absolute stiffness integrand is bounded by

.. math::

   C_{\rm mat}\frac{\|g_i\|\,\|g_j\|}{D}.

Bounded cofactors and parameter gradients reduce this to an integrability
test for :math:`1/D`. This is sufficient. When it fails, inspect the
numerators of the actual constrained functions before drawing a conclusion.

**Worked rail.** Take :math:`X(s,t,z)=(s,t(s+t),z)` on the unit cube.
The map is increasing in t away from the single transverse corner,
and :math:`D=s+2t`. The test function :math:`\widehat N=t` has
:math:`\partial_y N=1/(s+2t)`. Its gradient is unbounded, yet the
energy integral in a transverse square is finite. Split along the
diagonal. On the first triangle :math:`(s,t)=(r,ra)` the Jacobian
of this new change of variables is r. The transformed reciprocal is
:math:`1/(1+2a)`. On the other triangle use :math:`(ra,r)` to
obtain :math:`1/(a+2)`. Both are bounded.

.. figure:: ../_static/atlas/duffy.svg
   :class: atlas
   :alt: Two triangular Duffy maps concentrate quadrature near one transverse corner of a volume.

   Duffy rearranges quadrature and includes the radial measure. It adds
   no displacement data and leaves the unbounded derivative in the example
   unchanged.

**Counterexample.** For :math:`X(s,t,z)=(s,st,z)` a whole face
collapses to a line. Now :math:`D=s` and the same function has a
derivative :math:`1/s`. Its energy contains
:math:`\int_0^1 ds/s`, which diverges. Every finite interior Gauss
rule returns finite numbers. Even prescribing a high order cannot
make that function admissible.

Integration choices for fitted fields
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 23 37 40

   * - Certified class
     - Local reasoning
     - Action before or during integration
   * - Regular closed span
     - Positive lower bound for D
     - Tensor Gauss. Rational factors can still require order checks.
   * - Simple rails
     - Reciprocal grows like the inverse transverse distance
     - Split multiple corner neighbourhoods, orient the inward axes, use two Duffy triangles per affected corner.
   * - Isolated simple vertex
     - Three inward distances enter the bound
     - Split into three pyramids. The map :math:`(r,ra,rb)` contributes :math:`r^2`.
   * - Simple pole
     - A whole edge is one point
     - Tie its trace for single-valued displacement, then apply transverse Duffy.
   * - Quadratic pole
     - :math:`D` scales as :math:`(s+t)^2`
     - Tie the trace first. The along-edge derivative and the geometric edge tangent vanish linearly. Each cofactor numerator gains one power.
   * - Mixed boundary zeros
     - One radial bound may miss another vanishing direction
     - Divide into corner boxes and ordered sectors. Verify numerator lower bounds for every ordering before using its power transform.

The numerator cancellation at a quadratic pole is a property of the
**reduced space**. Checking individual unconstrained functions and tying
them only after integration can encounter divergent entries. For mixed
zeros, :doc:`singular-maps` gives the coefficient inequalities and exact
sector weights. Surface loads need a separate check on the two tangents
and the selected physical area. A volume argument does not provide it.

Read `Takacs and Jüttler on existence of stiffness integrals
<https://doi.org/10.1016/j.cma.2011.08.023>`_ before
`Duffy on singular quadrature <https://doi.org/10.1137/0719090>`_.
The first question is whether the integral exists. Only then is it
useful to ask how rapidly a rule approaches it.


7. Put the displacement basis in physical space
------------------------------------------------

This is a **different choice of field**. Sections 7–9 describe an
immersed calculation. For the fitted C5 refinement rule instead, see
:doc:`../explanation/fitted-thb`.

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

8. The price of immersion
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


9. Integrate with the geometry, assemble on the grid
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

An alternative when the cuts admit physical sections
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Take the same straight material segment and move its two interior
Bézier controls along it, preserving positive speed. An interior Gauss
station now lands at a different point. It may even land on the other
side of a Cartesian knot. The exact integral is unchanged. The two
finite sums assigned to the adjacent leaves need not agree. Comparing
total volume alone cannot expose this redistribution.

For two swept profiles with a common projection, suppose the geometric
contract yields disjoint material rectangles at each station. Write one
of them as

.. math::

   x=X(s),\qquad L_y(s)\le y\le H_y(s),\qquad L_z(s)\le z\le H_z(s).

The five graphs are cubic in the same parameter and the sweep is
strictly increasing. A triangular end can have zero width at one
station. Only the interval endpoints matter for the integral. The
constructor checks the complete control rows before discarding the
interior speeds. This permits boxes on either side of a T junction
to be integrated independently.

For a grid leaf starting at :math:`y_0` with pitch :math:`h_y`, clip
the two bounds to unit leaf coordinates. Denote the results by
:math:`l_y,u_y`. The contribution along this axis is

.. math::

   P_b(s)=h_y\,\frac{u_y(s)^{b+1}-l_y(s)^{b+1}}{b+1}.

Use the same primitive in the third direction. Split the sweep wherever
any of the five graphs crosses a knot plane. On a remaining interval
inside the leaf's x range, the integrand for one moment is

.. math::

   t_x(s)^a X'(s)P_b(s)P_c(s).

Its degree is at most 12 + 2 + 15 + 15 = 44. A 23-point rule integrates
that polynomial in exact arithmetic. Root locations and accumulated
values in the implementation use floating point. At a mitered perimeter
a horizontal section instead shrinks with the circular setback. Angular
quadrature there has no such polynomial guarantee.

A full cell can bypass even this construction. In every relevant sweep
slab, use the largest lower and smallest upper Bernstein ordinates to
bound a rectangle contained in material. A Cartesian cell enclosed
throughout all overlapping slabs receives analytic tensor moments once.
Exclude that cell from the remaining volume sums. A cell lacking this
proof stays in the section calculation. Its boundary load is independent
of that decision.

The `three-partition study <https://github.com/jeffwitz/SolidCraftTrivariate/blob/66c5181f733aed209e2edd561cf94c9f3b819eef/docs/results/mixed-physical.md>`_
checks a partial partition and two closed partitions at fixed physical
grid. Such agreement isolates the integration and support choices.
A field can pass this test while its spatial resolution remains inadequate.


.. figure:: ../_static/atlas/mixed-sections.png
   :class: atlas
   :alt: At X = 24 mm a conforming partition introduces extra vertical lines. At X = 0 both voids are visible. A separate THB grid covers both slices.

   Two sections of one rounded solid. In the top row an additional
   line continues a split from another station. The partial integration
   rule never needs that line. In the bottom row the transverse cuts
   meet. Darker green indicates a **three-dimensional** inclusion
   proof. A square that looks full in this section may still meet a
   void elsewhere in the leaf, or the sufficient test may be inconclusive.

A moving internal wall can itself disappear from the integral. Take
two adjacent rectangles with equal height bounds and a common divider
:math:`m(s)` in width. Write :math:`P` for the clipped primitive on
that axis. On every station,

.. math::

   [P(m)-P(a)] + [P(b)-P(m)] = P(b)-P(a).

The implementation proves equality of the complete dividing graphs
in a common parameter before looking for crossings with grid planes.
At T junctions, compare only strips with identical material spans.
The orange line above illustrates a removable subdivision. A real
gap between the two curves, however narrow, breaks this identity.
The original incidences remain essential to the topology of a support.

**A disconnected support can transmit a fictitious load.** Imagine two
bars with a narrow slot and one Cartesian basis function reaching across
both. Integrating each bar exactly still leaves one shared displacement
coefficient. Compress one bar with zero Poisson ratio. Nothing should
move on the other. The first map shows how that test can fail.

.. figure:: ../_static/atlas/split-support.png
   :class: atlas
   :alt: Only the left bar is loaded. A common spline induces nonzero axial stress on the right. With separate coefficients the right bar stays at rest.

   Axial stress from the `one-sided loading control <https://github.com/jeffwitz/SolidCraftTrivariate/blob/acfb54a5/docs/results/mixed-separated-field.md>`_.
   The same grid admits different numbers of independent coefficients.

For each truncated function N, intersect its open positive set with the
interior of the solid. Give each connected component its own copy of N,
zero on all other components. Summing the copies recovers N. At an
interior zero of a nonnegative differentiable function the gradient
vanishes, so this split preserves first derivatives in material. A
ligament connects two regions only if it lies inside the support and
has positive thickness. A path around the slot outside the support
cannot connect them.

Use the original incidences for this graph. Split the moments and the
loads when one leaf contains two fragments. Choose extension donors on
overlapping material and pair clamp traces on the same component. In the
`two-cut support audit <https://github.com/jeffwitz/SolidCraftTrivariate/blob/659d7f4f/docs/results/mixed-support-connectivity.md>`_,
every occupied leaf on the local grid was connected. Yet 159 functions
reached multiple components. Checking leaf occupancy alone misses them.

What does THB depth five say about the geometry?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**Both atlases now have a depth-five result.** The *atlas* is the
collection of volume maps used to integrate over the material. The
*field* carries the unknown displacements. In this example the
refinements halve the transverse grid spacing five times near the
walls. They belong to the immersed field. Changing the atlas leaves
those grid planes in place.

.. list-table:: Matched comparison on the rounded two-cut part
   :header-rows: 1
   :widths: 31 33 18 18

   * - Integration domain
     - Displacement field
     - Free DOFs
     - Calculation
   * - Earlier atlas, 622 native charts
     - Immersed Q2 C¹, THB depth 5
     - 65,970
     - 49.01 s
   * - Mixed atlas, 449 pieces from the sketches
     - Same immersed Q2 C¹ space, THB depth 5
     - 65,970
     - 52.45 s
   * - Reference mesh, 179,655 tetrahedra
     - Quadratic FEM with local cubic enrichment
     - 995,340
     - 105.78 s

The two spline runs share the physical frame, 26,793 leaves, basis
extraction, support extension and clamp. Each integrates its own
stiffness and loads, then solves for new coefficients. The new atlas
starts from the operations without the cached solid. The THB
hierarchy and extension come from the earlier atlas. This isolates a change
of integration domain, including small differences between boundary
fits. The next experiment builds a new hierarchy from wall
curvature instead.

.. figure:: ../_static/atlas/matched-five.png
   :class: atlas
   :alt: Each row shows the FEM, earlier atlas and mixed atlas on the same section. Both THB calculations recover the right-hand raster peak.

   The crosses mark the largest sampled stress in each section. The
   0.05 mm inspection grid reaches very close to the wall. It gives
   a different observable from a profile at a fixed distance.

.. figure:: ../_static/atlas/matched-profiles.png
   :class: atlas
   :alt: All three profiles peak at the right tip in the first section and at the left tip in the second. The lower rows magnify the differences.

   At 0.5 mm inside the wall, each profile uses the same 2,224
   physical stations. All three calculations pick the same station
   in each section. The winning tip changes sides between sections.
   The mixed relative von Mises errors against FEM are 0.496% and
   0.585%. At 1 mm on the first plane the FEM peak still changes
   lobes during refinement. Its location remains unresolved.

.. figure:: ../_static/atlas/matched-tip.png
   :class: atlas
   :alt: Signed von Mises differences near the right tip, with a finer scale for the change between the two integration domains.

   The two central panels use the same scale. The right column
   isolates the change between the two immersed fields. Its scale
   is almost eight times finer.

The `matched study <https://github.com/jeffwitz/SolidCraftTrivariate/blob/28d0a632/docs/results/mixed-matched-five.md>`_
reports a maximum change of 0.0264% across the four profile norms
when switching atlases. The change with quadrature order can be
larger. The data support transfer on this case. They cannot establish
which geometric fit is more accurate. The THB timings include
integration, the basis audit, assembly and solution. Geometry
construction and sampling are separate. The FEM time is historical.

The mixed route recovers the integration sections from 27 local
B-spline strips, two triangular prisms and 84 rational bands. The
sections match the direct partial construction byte for byte. The
strips end at incompatible transitions. A T junction alone does not
define a T-spline basis. These stress maps test neither a global
U-spline basis on the partial partition nor displacements represented
by the geometric control points.

Can the mixed atlas choose its own grid?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Yes, for a class of swept walls. The next experiment starts with the
same sketches and loads. It discards the old grid. The mixed atlas
supplies integration charts and identifies which walls are exposed.
An immersed Q2 C¹ field supplies the unknowns. The FEM enters only
after the new solutions are complete.

**Find curvature on the boundary.** Work in the sweep frame, with
height :math:`z`, sweep direction :math:`x` and depth :math:`y`.
A single curve in the :math:`xz` plane can bound material over
several depth intervals. Group coincident Bernstein traces on each
slab. Split the depth intervals at all their endpoints. Cancel
oppositely oriented pairs on the common part. This removes internal
dividers even at a T junction. A short exposed remainder still
contributes a wall.

For a regular planar trace :math:`(x(t),z(t))`, compute

.. math::

   \kappa(t) = s \frac{x' z'' - z' x''}{(x'^2 + z'^2)^{3/2}},
   \qquad \alpha = \min(h_x,h_z)\,\kappa(t).

Here :math:`s` is +1 on the upper boundary of a material interval
and −1 on the lower boundary. A positive value identifies a concave
bend in this convention. The derivatives come from the trace itself.
The sign and magnitude are sampled numerically. A small span at a
partition line does not, by itself, trigger refinement.

**Decide where to subdivide.** On a circular arc of radius :math:`R`,
the dimensionless quantity :math:`\alpha` is the smaller transverse
pitch divided by :math:`R`. It estimates the change in tangent angle
across one pitch. Scaling both the part and the grid preserves it.
The graded rule applies the following steps from the first level.

#. Retain samples above an initial angular threshold of 0.12. Include
   nearby cell centres within 2.4 pitches in scaled coordinates to
   leave room for quadratic supports. Pair the base rows at the clamp.
#. Halve the two transverse pitches within the marked region. Keep
   the depth spacing. Repeat inside the previous region until no
   marker remains or the requested depth is reached.
#. Count candidate free components after applying the clamp, before
   removing void and weak supports. If this exceeds budget, raise the
   threshold. If it fits, try smaller thresholds down to 0.06. The
   search changes the angle by factors of :math:`2^{1/8}`. It only
   counts candidate grids. The selected grid needs one elastic solve.

.. figure:: ../_static/atlas/auto-levels.png
   :class: atlas
   :alt: At the smaller budget the broad first two bands stop at level four. Angular grading from level one recovers a fifth level around each tip.

   Same section, different mechanical grids. The orange region marks
   level five. The magnified views show how much of the tip it covers.
   The 65k and 80k budgets count components before support removal.

**Would a first solve help?** The alternative labelled *Curvature*
reserves two levels for every concave bend. *One pilot* starts with
these two levels, solves for a coarse stress and gives more weight
to places where a nominally free wall carries a spurious traction.
For a wall of exposed depth :math:`L` and nonzero applied traction
:math:`\bar t`, use

.. math::

   r = \frac{1}{\lVert\bar t\rVert}
       \sqrt{\frac{1}{L}\int_{y_0}^{y_0+L}
       \lVert\sigma_hn\rVert^2\,dy},
   \qquad
   \alpha_{\mathrm{pilot}}=\alpha\sqrt{1+\min(3,r)}.

Five Gauss points estimate this depth average. The residual can
increase the weight by at most a factor of two. It cannot remove a
geometric marker. This local check does not bound the stress error
or cover all sources of disequilibrium.

.. figure:: ../_static/atlas/auto-stress.png
   :class: atlas
   :alt: FEM and five independently marked immersed grids on sections A and B. The raster maxima are at the right tip on both sections.

   Each raster uses the same scale and the same inspection points.
   To see the differences hidden by this scale, follow a line at
   constant distance from the wall.

.. figure:: ../_static/atlas/auto-profiles.png
   :class: atlas
   :alt: Around the FEM maximum the four-level curvature solution moves the peak on B. The graded solution follows the old grid more closely.

   Close-up at 0.5 mm inside the wall. The two lower plots show the
   pointwise differences in MPa. Zero on each horizontal axis is the
   FEM peak. The full profile norms below use all 2,224 stations on
   each plane.

.. list-table:: Relative von Mises profile differences against FEM at 0.5 mm
   :header-rows: 1
   :widths: 32 17 17 17 17

   * - Grid
     - Free DOFs
     - Calculation
     - A
     - B
   * - FEM reference
     - 995,340
     - 105.78 s
     - —
     - —
   * - Earlier atlas
     - 65,970
     - 49.01 s
     - 0.5002%
     - 0.5857%
   * - Curvature 65k
     - 53,166
     - 24.15 s
     - 0.6199%
     - 0.6985%
   * - One pilot 65k
     - 53,685
     - 41.29 s
     - 0.6137%
     - 0.6906%
   * - Curvature 80k
     - 64,143
     - 33.62 s
     - 0.5000%
     - 0.5827%
   * - Graded 65k
     - 53,976
     - 23.86 s
     - 0.5895%
     - 0.6923%
   * - Graded 80k
     - 64,650
     - 32.19 s
     - 0.5828%
     - 0.6813%

**What improved?** Graded 65k met the cost and accuracy thresholds
for a cheaper solution. It used 18.2% fewer unknowns. The peak
moved by 0.052 mm on B, compared with 0.255 mm for both four-level
fields. The pilot alone took 16.62 s. Curvature 80k slightly improved
both profile norms over the earlier atlas, but its worst peak amplitude
error increased. No grid passed all the stricter accuracy tests.

The `automatic refinement study <https://github.com/jeffwitz/SolidCraftTrivariate/blob/a88c2e78/docs/results/mixed-auto.md>`_
includes the failed criteria and higher-order integration checks.
These single timings include grid selection, integration, assembly
and solution. The mixed atlas also uses a different integration rule.
Geometry preparation and evaluation are separate. A concave-wall
criterion can miss loads on flat faces, convex features and variations
along depth. Two sections of one part cannot establish its accuracy
on a different geometry.


Why the central band missed the peak
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In the earlier figures below, the only depth-five result comes from
the archived 622-chart atlas. The mixed fields use a uniform grid or
a single central refinement. They answer a different question about
shared and separated coefficients on a fixed grid.

**Check where the grid is fine.** Separating a coefficient changes
which pieces of material can move independently. It preserves the
local polynomial degree and leaves the grid planes in place. A single
smooth polynomial piece can still span an entire stress concentration.
Inspect both the connectivity of each support and the cell size near
the features of interest.

.. figure:: ../_static/atlas/mixed-resolution.png
   :class: atlas
   :alt: At the right tip of the opening the central refinement misses the reference station. The second grid has small cells at both tips.

   Actual background grids in one section. The ring marks the maximum
   on a profile 0.5 mm inside the wall. The upper cell at the ring is
   5.37 by 5.56 mm. In the lower grid the transverse pitch there is
   0.12 mm. The reference station serves only to inspect the grids.

.. figure:: ../_static/atlas/mixed-stress.png
   :class: atlas
   :alt: Both central-band fields place the raster maximum on the left. The FEM and depth-five THB fields place it on the right.

   Two sections on one scale. Crosses mark the maximum of each raster.
   Raster samples can lie closer to the wall than the offset profile.
   These are different observables.

In the `paired stress comparison <https://github.com/jeffwitz/SolidCraftTrivariate/blob/6ddf898d106f/docs/results/mixed-plane-replay.md>`_,
the central band with 16,746 free components has relative von Mises
profile errors of 68.18% and 68.09% against a whole-solid FEM with
995,340 free components. Separating disconnected supports brings the
count to 16,806 and the errors to 55.09% and 55.11%. It still misses the
first profile peak by 40.58 mm. The published depth-five field with
65,970 free components locates both profile peaks and reduces the errors
below 0.6%. Its integration atlas and support extension also differ.
Only the shared/split pairs isolate the choice of support treatment.
The matched test above shows that the mixed atlas also resolves these
profiles when given the same fine space.

**Local geometric continuity answers a different question.** A complete
station between tensor cells can be removed from a spline strip if
reinsertion recovers every Bernstein coefficient. The strip can stop
at a T junction, a degree change or a prism. These decisions affect
geometry storage. They do not determine the connectivity of a physical
displacement function spanning several strips.

A different error can occur before integration. Suppose the source is
a straight segment with ordinate :math:`y=m x+b`. For a cubic sweep with
Bernstein coefficients :math:`X_i`, choose :math:`Y_i=m X_i+b`.
Partition of unity then preserves the line exactly at every station.
Rounding the two inner ordinate controls separately can bow the segment,
even if the ends are exact. Check collinearity in homogeneous coordinates,
positive weights, projection order and any pinned junctions before using
the identity. The `straight-rail check <https://github.com/jeffwitz/SolidCraftTrivariate/blob/9654906967a2eb9de20171f47463f739728f5cdd/docs/results/mixed-affine-rails.md>`_
compares to the ideal solid separately from the partition comparison.

Which integration method answers which question?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* **Tensor Gauss on regular charts** approximates smooth, generally
  rational pullbacks. Increase order without changing the field to
  diagnose integration error.
* **Duffy or ordered sectors** cancel known integrable powers in fitted
  stiffness terms. A finer quadrature leaves the displacement space and
  the inverse-map amplification intact.
* **Composite Gauss with physical moments** evaluates a bounded physical
  gradient and uses the chart only for position and measure. Even on
  a certified rail the physical rule does not need the fitted inverse
  or its singularity cancellation. The geometric admission checks remain.
* **Surface quadrature** has its own area factor and order. To isolate
  volume error, keep load quadrature fixed. To test the boundary, vary
  its order while monitoring area, force and moment.

Refining the field changes the best attainable solution. Refining only
integration changes the discrete bilinear form. Refining the displayed
mesh changes neither. Mixing these three experiments hides the cause of
an apparent improvement.


10. Worked example · two intersecting cuts
--------------------------------------------

.. note::

   **Historical immersed comparison.** The 86-parent example below is
   not the :doc:`shared C5 study <../tutorials/shared-study>` with 64
   parents. The early fitted trial, grid refinements and timings here
   do not measure the current fitted THB worker.

See the :ref:`side-by-side stress maps <crossed-field-maps>` and
the :ref:`two traces on a compressed join <crossed-field-seam>`.
The calculations below explain the checks behind those pictures.

What went wrong
~~~~~~~~~~~~~~~~

A solid with intersecting voids contains short, strongly compressed
charts near their transitions. The material is homogeneous. Some
partitions are entirely internal. There is no physical reason for an
internal seam to carry a different stress law. The difficult points in
this example were close to the ends of seams. An interior face sample
missed them.

An earlier fitted trial gave a displayed von Mises value near 1,197 MPa.
Differentiating its stored rational field at higher arithmetic precision
reproduced the value. At two further physical probes, one-sided evaluations
reached about 4,591 and 6,345 MPa. Improving visual interpolation could
not repair those derivatives. Several attempts to reduce jumps by
constraining traces also worsened local traction agreement. This is the
reason to test local equilibrium independently of smoothness.

Consider the following controlled change. Preserve the material maps,
support and load. Move the unknowns to the physical spline grid. Then
integrate on the native restrictions, including the highly compressed
ones. The equations for the grid do not refer to a particular cut, an
edge identifier or the locations of the troublesome probes.

Account for the numbers
~~~~~~~~~~~~~~~~~~~~~~~~

Use :math:`E=70\,000` MPa, :math:`\nu=0.33`, a fully clamped base
and uniform traction :math:`(0,0,-1)` MPa on the opposite end. The
example has **86 parents**, **622 temporary domains** and **1,258
paired faces**, including 530 between different parents. There are
no independent displacement coefficients on those faces in this space.

A :math:`13\times21\times13` grid has pitches approximately 3.69,
3.83 and 3.85 mm. Its cardinal lattice has
:math:`15\times23\times15=5175` scalar coefficients before constraints.
With only the base pairing it would have :math:`15\times23\times14=4830`.
Extension and the clamp together leave 4,772 independent scalar
coefficients, or **14,316 vector components**. The quadrature at order
16 visits 44,752,896 volume points. None of those counts is the number
of nodes used to draw the result.

The computed loaded area is 3,066.948 mm². Multiplying it by the traction
gives −3,066.948 N in z. The support reaction is +3,066.948 N to the
shown precision. The projected residual ratio is :math:`3.61\times10^{-14}`.
On a four-by-four face rule the area-weighted interparent traction jump
is :math:`1.82\times10^{-15}` MPa RMS. The automatic regularity of the
basis explains the latter value. A low-order polynomial with the wrong
amplitude could also pass that check.

.. figure:: images/material-sections.png
   :class: atlas
   :alt: Orthogonal sections through the same sampled stress maximum. One shows a curved aperture, the other a slot ending inside the part.

   Order 16. The two planes intersect at the circled sample near
   (29.596, −19.470, 32.668) mm. Both use a linear scale from 0 to 7.5 MPa.
   White regions contain no cut triangles. Section triangles interpolate
   exported point values. Narrow bands or straight segments in this
   representation must be checked against the coefficients.

At the previous probes (−13.065756, −24.2, 49.6) and
(20.749158, −24.2, 49.6) mm, direct evaluation now gives 1.525 and
1.593 MPa. The largest exported point value is 7.140 MPa *elsewhere*.
Von Mises stress is :math:`\sqrt{3s:s/2}` for deviatoric stress s.
Interpolating this scalar and taking the invariant of an interpolated
tensor can give different answers. Evaluate the field and its derivatives
at the requested physical position for a quantitative probe.

Change one thing at a time
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table:: Same grid and traction, surface order fixed at 16
   :header-rows: 1
   :widths: 32 18 23 27

   * - Material representation
     - Volume order
     - Energy (N mm)
     - Largest tensor difference (MPa)
   * - Original
     - 9
     - 1.753640758
     - 0.05290
   * - Original
     - 12
     - 1.753710289
     - Reference samples
   * - Alternative transition
     - 12
     - 1.753710298
     - 0.001547
   * - Original
     - 16
     - 1.753713186
     - 0.01297

The differences compare stress tensors in Frobenius norm at 213,346 common
physical points on the original order-12 output. The alternative
transition repartitions the same material. If the box, space, constraints
and integrals were identical, a change of integration charts would leave
the Galerkin system invariant. Chart-dependent quadrature and numerically
selected extensions are reasons to measure the difference. Comparing
coefficient numbers from unrelated discretizations would not test this.

A separate check at volume order 12 uses a local FEM model with
seven quadratic bricks per axis and 7,098 free displacement DOFs,
driven by displacements transferred onto its artificial boundary. Along a
line starting at (−13, −13, 50) mm the spline gives 1.936 and 1.916 MPa
at depths zero and 0.1 mm. The brick calculation gives 1.956 and
1.930 MPa. It checks local consistency conditional on those transferred
data. It is not an independent whole-part solution.

At that surface probe the traction error was 0.0731 MPa. Across the
loaded end an eight-by-eight sampling check found 0.1035 MPa RMS and
0.740 MPa at the worst sample. **Stress continuity and exact pointwise
enforcement of natural boundary data are different properties.** The
weak form imposes traction through virtual work. This example does
not establish a converged peak or a uniform error bound.

Place the next functions without a reference solution
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The continuous stress in the previous example still puts the peak too
far up the flank. A small algebraic residual means that the discrete
equations were solved. It says little about displacement modes absent
from the space. Where should we add those modes?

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

.. figure:: physical-thb-grid.png
   :width: 100%
   :alt: Actual THB leaves on the same section before and after equilibrium marking. The final grid concentrates near the tips.

   The dashed boxes locate the enlarged tip below. Cell colour encodes
   subdivision depth. The white opening contributes no stiffness.
   Both counts are for the three-dimensional problem after constraints.

**When is another solve useful?** The purpose of a pilot is to decide
where to refine. If the new grid reaches a fixed depth or pass limit,
its pilot cannot add cells. Integrate and solve that grid directly
at the requested order. A second order on that same grid remains
useful for a separate quadrature check. If a stopping test depends
on the solution, evaluate it first and recheck it at the final order.

For a straight sweep, consider a second choice. Predict the transverse
bands from curvature up to one level below the limit, then solve for
the actual load. Extend the bands using the same equilibrium marking
and retain the tightest bends in the last split. This can take just two
solves. The price is a different space. The marked region can vary
along the sweep, but its axial pitch does not shrink. Highly localized
loads or end effects can need the spatial splits of the full loop.

**Audit the decision.** Compare successive displacements and stresses
at the same surface stations, the strain energy and the sampled peak.
A depth or cost limit stops work even if these quantities keep changing.
This indicator ranks candidate cells. It gives no guaranteed bound on
energy error or pointwise von Mises stress, especially near cut supports,
sharp edges and anisotropic cells.

**Only then compare with an independent calculation.** The whole-body
tetrahedral FEM with local cubic enrichment uses **995,340 free
displacement DOFs**. At 0.5 mm inside the wall, the original 14,316-DOF
grid missed the primary maximum by 2.81 mm and chose the other tip on
the second section. The 80,469-DOF automatic field picks the same tip
as FEM on both sections, with separations of 0.207 and 0.052 mm.
The earlier 65,970-DOF transverse field selected the same samples as
FEM on both profiles. Refining a different set of functions need not
improve every local observable. See the `paired measurements and limits
<https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/adaptive-grid.md>`_.
The first 1 mm profile has competing peaks and its FEM location did not
stabilize. None of these comparisons determines a global maximum.

.. _crossed-cut-elapsed:

.. csv-table:: Original wall times for the whole crossed cut
   :header: "Field", "Free DOFs", "Calculation (s)", "Command (s)"

   "Physical C¹ grid", "14,316", "31.98", "Unrecorded"
   "Transverse THB", "65,970", "288.39", "303.13"
   "Automatic THB", "80,469", "767.53", "782"
   "FEM P2 with local P3 (P5)", "995,340", "105.78", "107.13"

Each row counts free displacement components. The **calculation**
includes assembly, solution and equilibrium checks. The first three
rows use immersed displacement splines and certified charts for
integration. The archived automatic THB run includes four pilot solves,
marking and the final solve. FEM reads a previously generated mesh. The **command** includes
the calculation, startup and output, plus chart certification for THB
or volume sampling for FEM. Meshing and plotting are separate.
These single observations describe the work behind each field.
The runs differ in both accuracy and preparation.

**Replaying the same discrete problem.** A tensor Q2 gradient product
has degree at most four in each physical coordinate within one leaf.
It therefore suffices to add the 125 weighted monomials directly as
each point is mapped to its leaf. The local neighbour offsets are
also known before assembly. Each coordinate offset belongs to
the set {−2, −1, 0, 1, 2}. Symmetry leaves one central block and
62 opposite pairs. These changes avoid sorting individual points and
repeated scalar matrix entries. They preserve the integration rule.

In a `replay of both fields <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/thb-moments.md>`_,
calculation times on the same workstation were **50.57 s** for
transverse THB (65,970 free DOFs) and **191.30 s** for automatic THB
(80,469 free DOFs), with full command times of 65.74 and 206.80 s.
The selected cells and peak stations did not change. The automatic
run spent 101 s solving its five linear systems. A comparison that
times only its last solve omits the cost of choosing the space.

A later
`schedule replay <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/thb-schedule.md>`_
used four solves on the same adaptive hierarchy (80,469 free DOFs,
139.95 s calculation, 155.12 s command). Predicting bands from the
sweep took two solves (68,424 free DOFs, 87.96 s calculation, 102.38 s
command). The latter placed the 0.5 mm maxima within 0.052 mm of the
995,340-DOF FEM but raised the final equilibrium indicator from 0.125
to 0.212. The first 1 mm location differed by 2.893 mm. Neither run
demonstrates convergence of the global maximum.

**Applying elasticity without a second matrix.** Let :math:`t\in[0,1]^3`
denote leaf coordinates with physical widths :math:`h_j`. A monomial
:math:`t^a` differentiates in physical direction :math:`j` with factor
:math:`a_j/h_j` and exponent :math:`a-e_j`. The stress is linear
in these derivatives. For a test gradient with exponent :math:`a`,
the weighted stress integral follows by adding exponents,

.. math::

   M_d = \int_{K\cap\Omega} t^d\,dV,\qquad
   G_a = \sum_b M_{a+b}\,\sigma_b,\qquad
   \sigma(t) = \sum_b t^b\,\sigma_b .

Here :math:`M` uses the chosen integration rule. Differentiate the
trial field, form the six stress components and contract the moments.
Apply the transpose of differentiation, basis change and extraction.
Each leaf can do this independently. Each coefficient can then gather
its incident contributions. Internal force and support reactions live
in the full space. For the iterative solver apply the transpose of the
**current** clamp and extension to those forces.

When only the quadrature order changes, a previous positive factor
can precondition the new system if the free coordinates still agree.
An extrapolated coefficient may acquire support at the new order.
Its new row must enter the action even though it adds no free component.
Compare the true projected residual and force balance. Conjugate
gradients check the energy only along visited directions. A direct
factorization supplies a stronger pivot diagnostic. See the
`operator checks <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/thb-action.md>`_.

For the basis see `Giannelli, Jüttler and Speleers
<https://doi.org/10.1016/j.cagd.2012.03.025>`_. The selection rule uses
`Dörfler marking <https://doi.org/10.1137/0733054>`_. Compare this
elasticity indicator with `Divi et al. <https://arxiv.org/abs/2202.08763>`_
on stabilized immersed Laplace and Stokes problems. The equations,
boundary enforcement and treatment of weak supports differ here.
Their analysis does not establish reliability for this elasticity space.


11. A checklist for the next solid
-----------------------------------

#. **Material.** Record the intended and represented boundaries,
   approximation bounds, coverage evidence and region lineage. Compare
   total volume, boundary areas and load resultants independently where
   possible. Never let a display mesh decide which regions touch.
#. **Admissibility.** Classify the actual restricted maps. Identify where
   the determinant vanishes and what preimages coincide. For a fitted
   space inspect the constrained basis before assembly. For a physical
   space inspect the support plane, feature resolution and cut supports.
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

12. Annotated reading sequence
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
#. Follow the stiffness-existence and Duffy references in section 6.
   Then compare `generalized Duffy transforms
   <https://doi.org/10.1007/s00466-009-0424-1>`_ and the ordered-sector
   argument in :doc:`singular-maps`. Identify the power contributed by
   each integration transformation.
#. For fitted continuity follow :doc:`edge-continuity` and the
   analysis-suitable interface reference in section 5. Try replacing
   the constant transverse ratio by a linear one and count the degree
   of the resulting constraint.
#. For immersion read the support-conditioning review in section 8 and
   then the extension paper. Reconstruct the one-dimensional third
   difference by hand. Distinguish polynomial reproduction, a stability
   estimate, and a numerical support threshold. Each needs its own
   justification.
