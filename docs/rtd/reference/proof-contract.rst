The construction and proof contract
===================================

See :doc:`cad-to-iga` for a worked example of how this evidence selects
integration domains, field constraints and quadrature.

For the compiled straight sweep and the shared crossing, require the
:ref:`regular-span-certificate` on **every closed span**. A failed or
incomplete proof cannot be repaired by changing the quadrature.

A kernel operation must establish what material its candidate represents
before publishing it. The central claim is a construction with stated
preconditions and checked invariants, not a visually plausible boundary.
:doc:`kernel-philosophy` explains the design objective;
:doc:`persistent-volumes` explains the authoritative NURBS parents. Here we
separate the obligations that make their construction credible.

From admitted input to committed material
-----------------------------------------

.. figure:: ../_static/kernel-figures/proof-contract.svg
   :target: ../_static/kernel-figures/proof-contract.svg
   :alt: Overlapping locally regular maps and a negative dip between positive samples explain why separate proof obligations precede atomic acceptance.
   :width: 100%
   :figclass: kernel-figure

   Two illustrative counterexamples motivate the separate obligations before
   acceptance. The operation report must identify its actual certificates.

First, **admit the input**: validate its family, source material, parameters,
arithmetic bounds and supported feature configuration. Next, **construct a
candidate** without replacing the accepted model. Then establish the
required representation, interface, material and regularity properties.
Finally, **accept atomically**, or return the unchanged operand with a reason.

The current native straight-edge path implements this sequence in
`embedded_edge_edit <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/embedded_edge_edit/mod.rs>`_.
It edits prepared persistent parents, checks interfaces and side coverage,
checks added-material clearance, and only then replaces the transaction state.
Its public refusal returns the original envelope. These guarantees belong
to the admitted family in the
`capability contract <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/embedded-edge-treatments.md>`_;
they do not authorize an arbitrary curved-edge or pocket termination.

What each obligation establishes
--------------------------------

.. list-table:: Read the property, implementation and limitation together
   :class: kernel-contract-table
   :header-rows: 1
   :widths: 17 25 31 27

   * - Property
     - Method
     - Implementation and evidence
     - Limit
   * - Representation
     - Rational coefficient identities; exact insertion and elevation
     - `nurbs_volume.rs <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/nurbs_volume.rs>`_,
       `exact/spline.rs <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/exact/spline.rs>`_;
       `volume tests <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/tests/nurbs_volume.rs>`_
     - Exact for represented input, within storage and work budgets
   * - Shared traces
     - Oriented restrictions, common knot refinement and homogeneous
       cross-product identities
     - `nurbs_interface.rs <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/nurbs_interface.rs>`_;
       `interface tests <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/tests/nurbs_parent_interfaces.rs>`_
     - Equal interface images do not prove whole-body coverage
   * - Side incidence
     - Every parameter-side region covered exactly once by an interface or
       exterior declaration
     - `body validation <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/nurbs_body/validation.rs>`_;
       `body-view tests <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/tests/native_nurbs_body_views.rs>`_
     - Structural coverage is not physical injectivity
   * - Local regularity
     - Outward-rounded Bernstein bounds on the rational Jacobian
     - `spatial_certificate.rs <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/spatial_certificate.rs>`_;
       span records in construction reports
     - Strict positivity is local; budget exhaustion is inconclusive
   * - Target material
     - Constructor-specific partition, boundary and separation arguments
     - `Template certificate <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/embedded_edge_templates/certificate.rs>`_,
       `edit clearance <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/embedded_edge_edit/clearance.rs>`_;
       `template tests <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/tests/embedded_edge_templates.rs>`_
     - Depends on valid source material and admitted geometry
   * - Analysis admissibility
     - Space, quadrature and mechanics qualification for a named family
     - :doc:`verification` and its linked studies
     - Deferred for the general native parent editing path

An interface identity cannot exclude a remote overlapping block. A positive
Jacobian makes the map locally orientation-preserving, but does not exclude
global self-overlap. Equal volume alone cannot distinguish a missing region
from an equally sized excess. These are different failure modes; combining
unrelated successful checks is not a substitute for the missing argument.

For prepared planar templates, the actual construction checks strict
bilinear corner determinants, cancellation of oriented internal edges,
equality with the source boundary, and a simple positively oriented source
boundary of degree one. Together these support its coverage and nonoverlap
argument; extrusion then uses the admitted positive axial translation.
For an edited fold, a separated contact triangle, regular spans and
added-material clearance supplement the unchanged valid source. Neither
proof can be extended to arbitrary inputs by retaining only its area check.

Exact identities and numerical certificates
-------------------------------------------

Coefficient equality uses rational arithmetic, as described in
:doc:`exact-arithmetic`. The spatial certificate instead encloses the integer
homogeneous input after binary scaling and propagates **outward-rounded
intervals** through Bernstein products and subdivision. Positive weight
bounds and a bound on the homogeneous Jacobian numerator yield a bound on
the physical determinant, accounting for the fourth power of the weight
denominator.

This is a continuous enclosure over the reported domain, unlike evaluation
on a finite grid. A strict positive lower bound establishes the declared
regularity property. A nonpositive witness is recorded separately from an
unresolved enclosure. Exhausted subdivision depth, unsupported arithmetic or
insufficient bounds must not become success: they yield a refusal or an
``Indeterminate`` certificate as appropriate to the API. Conservative
clearance predicates can also refuse an edit that a stronger method might
eventually prove feasible.

Three statuses, not one validity flag
-------------------------------------

.. figure:: ../_static/kernel-figures/three-statuses.svg
   :target: ../_static/kernel-figures/three-statuses.svg
   :alt: Physical geometric validity, parameter-map regularity and analysis admissibility are separate conclusions.
   :width: 100%
   :figclass: kernel-figure

   A valid CAD material domain need not have an everywhere regular chart or
   a qualified analysis discretization.

The `D4 decision <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/decisions/2026-11-30-cad-first-singular-geometry.md>`_
permits declared boundary-singular CAD constructions with a separate proof
of their physical image, injectivity, shell and coverage. It does not
permit an undeclared fold or interior inversion. A failed strict-positivity
check cannot by itself decide every CAD case, and a singular construction
must name its singular set and supporting argument. Conversely, the current
native prepared-edge capability certifies regular closed spans and declares
an empty singular set; D4 is not its fallback for a failed candidate.
Analysis remains a separate qualification in either case. For the
polynomial Rust solver alone see the :doc:`appendix <singular-maps>`.

Evidence, replay and development cadence
----------------------------------------

A **runtime certificate** checks the actual candidate under the implemented
assumptions. A **regression corpus** checks that the implementation continues
to accept and refuse representative cases; preserve known counterexamples.
An **independent oracle**, such as
`STEP readback <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/tests/references/embedded_operations_step.py>`_
or a section-area calculation, checks another observable using a different
route. Its agreement is valuable evidence, not universal shape equality.

`History replay <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/embedded_edge_edit/history.rs>`_
audits the source, reconstructs the operations and compares the complete
stored body. It establishes consistency with that canonical construction,
not cryptographic authorship or an independent replacement for source
validity. None of these mechanisms is formal verification of the Rust
implementation itself.

The `T0–T3 cadence <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/validation.md>`_
runs focused checks during development and broad campaigns at milestones.
It changes test frequency, never the certificates or atomicity required
when a user invokes an operation. :doc:`verification` records the separate,
bounded claims made by the existing mechanics studies.
