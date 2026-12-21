Shared volumes, files and field identifiers
============================================

**Shared** refers to the source of the maps. It does not imply a single
NURBS block, a displacement coefficient at every geometry control, a
particular continuity class, or permission to solve any valid CAD model.

.. figure:: images/revision.svg
   :alt: Ordered design, saved certified revision, exterior restrictions for exchange and interior restrictions for analysis.

   The **design** defines material. The **revision** fixes one certified
   parameterization of it. The **study** binds one revision to loads,
   support, material, space and quadrature. A display is a view of one of
   these records. It cannot replace its source.

For the **compiled straight sweep and shared crossing**, every extracted
unit cube has positive weights, ``det J > 0`` and ``κ₂(J) ≤ 50`` on the
closed domain. See :ref:`regular-span-certificate` for what the bounds
mean. During the protected radius edit the constructor must also preserve
oriented connectivity and design owners. It either proves those properties
again or leaves the previous revision untouched.

Vocabulary and units
---------------------

Parent
    A persistent rational tensor volume with degrees, knots, weighted
    controls, orientation and design lineage. Internal knots need not be
    CAD faces. See :doc:`persistent-volumes`.
Span
    A nonempty knot box. Extraction gives a rational Bézier restriction
    retaining the parent address. In the shared crossing this is the curved
    hexahedral **macro**. A partial neighbour has an interface rectangle
    and a coordinate map, not just a matching edge length.
Field span
    A region for evaluation and integration of the displacement
    basis. At fitted level L there are ``8^L`` subspans per macro.
    Further proof or quadrature splits are not degrees of freedom.
Units
    Design lengths in mm, traction and modulus in MPa, force in N,
    energy in N·mm. Quantized host lengths are multiples of 1 nm. The
    low-level crossing edit API takes integer nanometres. Rational knots
    are parameter coordinates, not physical lengths.
Exactness
    Exact operations on quantized data include elevation, restriction
    and homogeneous trace comparison. For certified approximations the
    design support bound is at most ``APPROX`` (1 µm). ``HOST_MATCH`` is a
    separate check derived from the reported tessellation tolerance.
    Neither is a bound on solution error. See :doc:`proof-contract`.

Construction contracts
-----------------------

.. list-table:: Select by history and proof, never by exemplar name
   :header-rows: 1
   :widths: 21 41 38

   * - Constructor
     - Native geometry
     - Mechanical scope
   * - `Compiled sweep U1 <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/canonical-sweeps.md>`_
     - Complete untreated straight extrusion, zero or one top through or blind cut. Exact admissible sections, monotone stations and matched traces.
     - Rational section, cubic axial field. Share physical slopes only across compatible runs. No silent downgrade of an explicit sweep.
   * - `Protected insertion U2a <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/local-cavity.md>`_
     - One removal inside an admitted convex solid core. Retain the outer collar. An off-station floor can change the inner clocks.
     - Volumetric C⁰. A local opening treatment is separate. A non-level join cannot use the simple product rule.
   * - `Shared crossing U3/U4 <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/canonical-crossing.md>`_
     - Rectangular +Z extrusion, through cubic loop, blind cubic from −Y, upper outer round, equal lateral entrance bevel. Separated turns and clear treatments in the supported frame.
     - Dedicated fitted profile. Affine-corrected quadratic THB, C⁰ macro traces. Decline extra history, failed support bounds, missing owners or stale revisions.

A protected **local insertion** changes the core topology. A protected
**radius edit** of the crossing instead preserves the existing labelled
cell complex. See :doc:`../explanation/round-and-reuse`. For more histories
and the distinct host acceptance levels see :doc:`current-capabilities`.

What is saved and what is checked
-----------------------------------

* ``native_feature_v1`` contains the definition and ``native_nurbs_body_v1``
  with parents, interfaces and boundary regions. Save the immutable
  ``native-UUID-DIGEST.json`` companion with a desktop document. Its UUID,
  revision and body digest are not interchangeable. The shared crossing
  uses a distinct context with wide integer controls. The ordinary bounded
  Rust reader does **not** open these integers.
* Replay checks the complete definition and all stored span restrictions,
  including common homogeneous scale, orientations and design owners.
  The crossing requires material coverage and closure **and** positive
  Jacobian with spectral condition number ≤ 50 on closed **unit span
  cubes**. See :doc:`../explanation/construction` for the proof domains.
  If a bound cannot be established, the candidate is not accepted.
* STEP restricts exposed regions only. The compact crossing view can lower
  degrees exactly and, under a separate re-elevation bound, approximate
  high-degree polynomial spans for **exchange only**. Both STEP presets
  use floating coordinates. Neither changes the stored map nor supplies a
  new analysis input. The desktop additionally checks the signed revision,
  closed shell, support count, volume, bounds and surface witnesses.
* In the shared fitted run, ``feature.json`` is a snapshot of the same
  revision. ``geometry.json`` is the audit and ``source.step`` the derived
  projection. Verify ``native_parents`` and the revision binding before
  using the result. A second ``hex.jsonl.gz`` is **refused**.

Result keys
------------

.. list-table:: Do not infer the route from the words Rust, native or THB
   :header-rows: 1
   :widths: 26 39 35

   * - Record
     - Evidence
     - Interpretation
   * - Rust ``result.json``
     - ``field_basis = recipe_rational_axial_c1``, ``native_sweep_spans``; no ``recipe_columns``
     - Exact restrictions of the saved sweep for numerical integration
   * - Rust ``result.json``
     - Same field name with ``recipe_columns``
     - Temporary sweep preparation, not proof of shared storage
   * - Rust ``result.json``
     - ``polynomial_Q2_C0`` or ``polynomial_Q2_selective_C1``
     - Fitted polynomial field. Check the promoted faces and the inter-parent subset separately.
   * - Rust ``result.json``
     - ``field_basis = physical_q2_c1``, optional ``thb``
     - Immersed Cartesian field on eligible native material
   * - Fitted ``fitted.json``
     - ``engine = fitted-thb``, ``field_basis = recipe_fitted_thb``, ``native_parents``, ``step_sha256``
     - Shared crossing; verify the complete input, archive and receipt before readback

The dedicated worker accepts a homogeneous isotropic displacement job,
positive Young's modulus, −1 < Poisson ratio < 0.5, complete ``start``
clamp and one nonzero constant vector on the remaining planar ``end``.
No partial pressure mask, extra support, independent refinement steps or
user chart file. L0–L3, Gauss 4 or 6. The linked form budgets 30,000 macros;
the solver refuses more than 450,000 free components.

``hexes``, ``thb_spans`` and ``free_dofs`` count different things. Read
``reactions_n`` and ``energy_n_mm`` in the fitted receipt, not the Rust
keys ``reaction_force_n`` and ``strain_energy_n_mm``. The fitted run retains
``job.json``, ``solution.json`` (including optional ``reuse`` diagnostics),
``solution.npz`` (coefficients, levels, indicators), a VTU and a FieldCraft
archive. At L2/L3, inspect the separate L1 marking solve too. ``fitted.log``
records worker failures. A small ``relative_residual`` is not a peak test.

:doc:`../how-to/choose-route` · :doc:`../how-to/check-field-contract` ·
:doc:`../tutorials/shared-study` · :doc:`../how-to/solidcraft-fieldcraft`
