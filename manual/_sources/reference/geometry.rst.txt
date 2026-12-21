Geometry representation and certificates
========================================

For the compiled straight sweep and the shared crossing start with the
:ref:`regular-span-certificate`. It bounds distortion as well as proving
orientation on closed unit spans. This page separates the general map
identities from construction-specific requirements.

Rational tensor-product maps
----------------------------

The editable native representation is a complex of rational tensor-product
``NurbsVolume`` parents with explicit degrees, knot vectors, tensor shape and
homogeneous controls, assembled in a ``NurbsBody``. Each parent has the active
parameter domain defined by its knots. Temporary Bézier cells use a local
unit cube and retain their original parent intervals; extraction does not
replace persistent parents. Physical coordinates are in millimeters and
parameters are dimensionless. See the
`volume API <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/nurbs_volume.rs>`_,
`body API <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/nurbs_body/mod.rs>`_,
and :doc:`persistent-volumes`. The
`RationalBezierMap API <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/bezier.rs>`_
remains a low-level primitive used by derived views and earlier families.

.. figure:: ../_static/atlas/maps.svg
   :class: atlas
   :alt: A square, a pair of quadratic control polygons and the resulting curved coordinate grid.

   Analytical example with unit weights. The two middle controls lift their respective curves by half the control displacement at u = ½. The control panel uses a compressed vertical scale.

A model contains both geometry and topology. Geometry includes degrees, knots,
homogeneous controls and span domains. Topology includes block sides, oriented
face incidences, boundary status, provenance, and persistent identities where
the family provides them. Geometry equality alone does not define an
interface: restrictions must match under the recorded parameter orientation
and, for nested traces, under a certified refinement relation.
The construction rationale starts in :doc:`kernel-philosophy`; exact storage
and the separate proof obligations are explained in :doc:`exact-arithmetic`
and :doc:`proof-contract`.

NURBS span extraction and exact simplification
-----------------------------------------------

Native parents expose ``insert_knot``, ``elevate_degree``, ``remove_knot`` and
``extract_bezier`` through ``NurbsVolume``. Their shared
`exact spline operations <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/exact/spline.rs>`_
use rational arithmetic and preserve the map within checked degree, storage
and work budgets. Knot insertion changes a parent's representation, not its
persistent identity. Removal inverts insertion and verifies the recovered
representation by exact reinsertion; it supports the native degree range,
not only degree one. A knot that cannot be removed exactly is refused.

Earlier curve utilities in the
`NURBS curve module <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/nurbs_curve.rs>`_
extract active Bézier spans by exact knot insertion in integer/rational
arithmetic. The source degree and knot multiplicities are preserved as
provenance. A common integer scale represents rational knots; homogeneous
controls may be rescaled by a common nonzero factor without changing the
represented curve. Degree elevation and span subdivision are exact coefficient
transformations when they remain within checked arithmetic.

The crate also retains the separate legacy
`knot-reduction utilities <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/nurbs_knot_reduction.rs>`_.
That module removes only interior degree-one knots, and only when reinsertion
reconstructs every homogeneous control component exactly; nonremovable knots
are retained. This restriction does not describe the native parent API.
Neither route implements tolerance-based approximate knot removal. That is
a separate operation with a declared error measure and tolerance, as
in the knot-removal literature. Sampling alone does not establish exactness.
Unsupported degree, malformed/non-monotone knot vectors, nonpositive weights
where disallowed, and unrepresentable coefficients are rejection cases.
Native rational trace comparison accepts different positive gauges through
cross-product identities; see :doc:`exact-interfaces`. NURBS theory and
standard extraction operations are covered in Piegl and Tiller, *The NURBS Book*, 2nd ed.,
Springer, DOI <https://doi.org/10.1007/978-3-642-59223-2>. This reference
describes the general representation; it does not certify any particular
SolidCraft model.

For a concrete bounded family, see ``tests/references/nurbs_strip.recipe.json``
and the
`NURBS strip reference <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/nurbs-sketch.md>`_. The strip constructor requires compatible
monotone boundaries; it does not claim general reparameterization of arbitrary
NURBS profiles. For crossed profiles, see
``tests/references/nurbs_cross_oval.recipe.json`` and
``tests/references/nurbs_cross_bores.recipe.json``. The latter's exact event
contract is intentionally narrower than general algebraic surface
intersection.

Certificates and their domains
------------------------------

SolidCraft separates the following claims:

* **Representation fidelity:** the map equals its declared source geometry,
  or satisfies an explicitly bounded approximation contract.
* **Local regularity:** for a regular-map candidate, the denominator and
  Jacobian determinant stay strictly positive on a stated closed parametric
  domain. D4 also permits boundary-singular CAD maps when a separate
  construction-specific proof establishes physical validity; local
  regularity is not a universal CAD gate.
* **Injectivity:** the map is one-to-one on that domain. A positive Jacobian
  alone is local and does not establish global injectivity.
* **Trace compatibility:** adjacent maps induce the same oriented geometry on
  their shared face, possibly after a supported exact subdivision.
* **Coverage:** the union of the active block images equals the target
  material, with disjoint interiors and the required boundary.
* **Analysis suitability:** the resulting discrete space is conforming and
  meets the stated integration or mechanics checks. This is not implied by
  geometric validity.

Every certificate must name its method, domain, assumptions, bounds, and
status. Bernstein-form interval bounds can prove polynomial positivity when
all coefficients on a subdomain are strictly positive. Subdivision may make
the bound decisive; if a fixed depth or arithmetic budget ends first, the
result is indeterminate rather than a proof. The underlying positivity methods
are established in the literature. Powers and Reznick bound the degree needed
in Pólya-type representations for polynomials positive on polyhedra.
Boudaoud, Caruso, and Roy study certificates in the Bernstein basis, including
degree elevation and subdivision as ways to obtain decisive coefficients.
These are related mathematical results, not specifications of the exact
interval tests implemented here. In particular, a positivity result for a
polynomial on a simplex or polyhedron does not by itself establish the
project's rational-map certificate. SolidCraft's certificates are the code and
recorded audit outputs for each family. See V. Powers and B. Reznick, “A new
bound for Pólya's theorem with applications to polynomials positive on
polyhedra,” *Journal of Pure and Applied Algebra* 164(1--2) (2001), 221--229,
`DOI 10.1016/S0022-4049(00)00155-9 <https://doi.org/10.1016/S0022-4049(00)00155-9>`_,
and F. Boudaoud, F. Caruso, and M.-F. Roy, “Certificates of Positivity in the
Bernstein Basis,” *Discrete & Computational Geometry* 39(4) (2008), 639--655,
`DOI 10.1007/s00454-007-9042-x <https://doi.org/10.1007/s00454-007-9042-x>`_.

The `spatial certificate implementation <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/spatial_certificate.rs>`_,
`planar checks <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/planar.rs>`_,
`annular audit <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/annular_audit.rs>`_,
`polygon-prism audit <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/polygon_prism_audit.rs>`_,
and `curved-sketch audit <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/curved_sketch_audit.rs>`_
implement these checks. A positive sampled
determinant is diagnostic only. ``tests/test_planar_certificate.py`` and
``tests/test_annular_certificate.py`` provide independent reference checks;
the Rust tests exercise production APIs.

Exact polygonal input contract
------------------------------

``sketch_layer_partition_v1`` uses integer millimeter vertices and straight
segments. It accepts simple contours subject to the stock, count, and cut
limits described in the project README. It does not treat a polygon as a
sampled curve. Curved contours use their own families, with explicit degrees,
knots, homogeneous controls, and parameter conventions. The polygonal source
recipe and selected model preserve loop and feature identifiers; the audit
does not silently repair invalid contours.

Local validity is not global coverage
--------------------------------------

For a block map ``F``, a strict lower bound on ``det(DF)`` over the closed cube
establishes orientation-preserving local regularity. It does not rule out
global self-overlap. Likewise, matching every declared interface does not
prove that blocks cover the intended solid. Coverage checks compare exact
section areas or family-specific analytic measures and incidence structure;
independent point classification and STEP readback are supplemental oracles.
An oracle's positive sample set is evidence for those samples, not a universal
proof.

Analysis export
---------------

The existing ``export-analysis`` route creates a versioned conforming space
package for its supported geometry families and requested quadrature order.
It is a separate, bounded analysis route: the general native parent editing
path does not inherit that qualification automatically. Geometry degree,
trace orientation, exact degree elevation, common DOF numbering, and volume
quadrature are recorded according to the package schema. Analysis suitability
is then checked independently through affine-field reproduction, interface
rank, equilibrium residual, and mechanics benchmarks where provided. Geometry
certificates do not automatically transfer to a different analysis basis or
quadrature rule. See the `NURBS space compiler <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/nurbs_space.rs>`_,
`tensor assembly <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/nurbs_tensor_assembly.rs>`_,
`analysis space <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/analysis_space.rs>`_,
and `solver package <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/solver_package.rs>`_.

Bernstein bounds and rational maps
----------------------------------

Johnen, Remacle and Geuzaine give a method for bounding Jacobian determinants
of curvilinear polynomial finite elements with Bernstein coefficients; their
strictly positive lower bound certifies regularity and geometric validity for
the polynomial elements in their scope. This is a polynomial-element precedent, not a proof
of SolidCraft's rational-map implementation. For a rational SolidCraft chart,
the homogeneous determinant numerator and the weight denominator are checked
under the family's stated positive-weight assumptions; the denominator must
be accounted for before inferring the physical determinant sign. A failed
strict-positivity proof at the subdivision budget is recorded separately
from a demonstrated inversion. A boundary-singular fillet must also be
identified separately from a regular chart. Under D4, failure to prove a
strictly positive bound is not alone a CAD rejection; the candidate needs a
separate proof of its physical image, injectivity, shell and coverage.
`Johnen et al. (2013), Journal of Computational Physics <https://doi.org/10.1016/j.jcp.2012.08.051>`__.

For knot removal, Tiller presents algorithms with error analysis for rational
B-spline curves and surfaces; Eck and Hadenfeld study removal of one interior
knot and optimize the remaining degrees of freedom under several error norms,
including a continuous local min-max criterion. These are references for
tolerance-based removal methods, distinct from both exact removal routes
described above: W. Tiller, “Knot-removal algorithms for
NURBS curves and surfaces,” *Computer-Aided Design* 24(8) (1992), 445--453,
`DOI 10.1016/0010-4485(92)90012-Y <https://doi.org/10.1016/0010-4485(92)90012-Y>`_;
M. Eck and J. Hadenfeld, “Knot removal for B-spline curves,” *Computer Aided
Geometric Design* 12(3) (1995), 259--282,
`DOI 10.1016/0167-8396(94)00012-H <https://doi.org/10.1016/0167-8396(94)00012-H>`_.
