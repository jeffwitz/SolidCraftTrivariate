Current capabilities
====================

The table below is generated from ``docs/site/capabilities.json``. It keeps
library availability, SolidCraft integration, evidence and geometric scope
separate. A library capability is not automatically a qualified host
operation. Headless acceptance is not desktop GUI acceptance. A geometric
certificate is not an IGA convergence proof.

For the Rust admission tests and the scope of each numerical comparison,
see :doc:`singular-maps`.

.. figure:: ../_static/atlas/pocket.png
   :class: atlas
   :alt: A rectangular plate with a rounded blind cut.

   The gallery model ``plate_blind_pocket`` has nine blocks. Its visible outline alone cannot establish its partition or its mechanical admission. Consult the corresponding class and evidence below.

.. capabilities-start

Implementation snapshot: main ``c1d5bea44b0d1c5c0985ad2b058abed7c2e16c78``; S4.4 qualified production tree ``c90090f``; status dated ``2026-12-12``.

.. list-table::
   :header-rows: 1
   :widths: 17 12 12 16 18 25

   * - Capability
     - Status
     - Library
     - SolidCraft
     - Qualification
     - Scope and limits
   * - `Native extrusion <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/STATUS.md>`_
     - Integrated
     - Available
     - Qualified native path
     - Named sketch and recipe families, signed axial placement and desktop previews
     - Admitted sketch/recipe families; no universal sketch arrangement.
   * - `Prepared fillets and chamfers <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/embedded-edge-treatments.md>`_
     - Integrated
     - Available
     - Qualified, bounded scope
     - Generated vertical edges and end rims, plus a nine-sketch SolidCraft CLI sweep
     - Individual straight or curved sketch edges, tangent chains and whole contours. Unsupported corner transitions and collisions are refused.
   * - `Circular through cut / replay <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/through-cut-untreated-parent.md>`_
     - Integrated
     - Available
     - Qualified D10 headless path
     - Generated through-cut corpus and D10 witness
     - Local replacement or explicitly certified section rebuild.
   * - `Closed-profile subtractive extrusion <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/transverse-profile-cut.md>`_
     - Available in 0.6.4
     - Native section and transverse operators
     - Rectangular stock with supported sketch attachments
     - Saved desktop lateral cut with four cubic splines; STEP readback
     - Single certified closed contour. Side cuts admit separable stock and a bounded rectangular crossing of a circular pocket wall and floor. General intersecting spline cuts remain open.
   * - `Native feature history <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/decisions/2026-12-07-typed-native-operations.md>`_
     - Integrated
     - Available
     - Qualified, bounded scope
     - Isolated and named connected witnesses
     - Immutable sidecar, replace/replay, atomic refusal; no universal feature tree.
   * - `Exact STEP boundary <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/2026-12-08-step-face-orientations/README.md>`_
     - Integrated
     - Available
     - Qualified, bounded scope
     - OCCT closed-shell and orientation checks
     - Sewing, orientation and partial-region extraction; native parents unchanged.
   * - `Circular blind pocket <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/circular-blind-pocket.md>`_
     - Integrated
     - Available
     - Isolated GUI; connected headless witness
     - 50 generated quadrilateral prisms and named connected witness
     - Five parents first; nine-parent certified fallback; multi-span targets excluded.
   * - `Pocket opening treatment / depth replacement <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/2026-12-09-blind-pocket-depth-replacement/README.md>`_
     - Integrated
     - Available
     - Isolated GUI and headless
     - Native history replay and isolated host acceptance
     - Depth increase/decrease and replay; connected GUI remains unqualified.
   * - `Compact support of cap edits <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/plans/2026-12-07-s43-compact-cap-field.md>`_
     - Integrated, opt-in utility
     - Available as library API
     - Not wired to plugin or history default
     - 50-pose seeded invariance test; first certified band returned
     - Tries normalized bands 1/16, 1/8, 1/4, 3/8 in order; no monotonicity assumption; refuses if none certify.
   * - `G+Smo native parent export <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/gismo-native-parent-export.md>`_
     - Integrated
     - Optional CLI and library
     - Offline export
     - Asymmetric rational witness and whole-side interface tests
     - One XML geometry per persistent parent. Partial interfaces and mechanical analysis qualification are outside the native export contract.
   * - `Linear elasticity / higher continuity / THB <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/continuity-followup/README.md>`_
     - Integrated, named studies
     - Available in analysis tools
     - FieldCraft, named jobs
     - Named studies only
     - Separate analysis qualification; no general IGA solver coverage.
   * - `Rust mechanics on certified singular maps <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/s56-singular-rust/README.md>`_
     - Integrated
     - Rust polynomial Q2, C0
     - CLI and Simulation workspace (polynomial Q2)
     - Native sharp and filleted compact pockets; full stiffness and field comparison with SciPy
     - Gauss, transverse or pyramid Duffy, and certified mixed sectors. Single collapsed poles require a tied trace. Unsupported zeros refuse analysis.
   * - `Uniform h refinement of certified native Q2/C0 fields <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/s61-h-refinement/README.md>`_
     - Integrated
     - Rust certified polynomial Q2/C0; exact uniform h levels
     - CLI, companion and Simulation workspace; Rust only
     - 50 generated rail cases at h0/h1; native five-parent filleted pocket solved at h0/h1/h2
     - Cell budget is plan.max_cells; adaptive, anisotropic and external-engine refinement are not admitted. Display samples currently follow analysis cells; no graphical S6.1 reception yet.
   * - `Common C0 mechanical job, Rust and G+Smo <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/s52-common-reception/README.md>`_
     - Integrated
     - Optional external G+Smo driver
     - CLI and Simulation workspace (polynomial Q2)
     - FieldCraft h0, native through cut, chamfer and regular nine-parent pocket
     - The regular pocket uses rational Q2 on 34 conforming cells. The chamfer uses polynomial Q2 on the original degree-four geometry.
   * - `MFEM serial NURBS elasticity <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/mfem-native-q2/README.md>`_
     - Integrated
     - Optional MFEM 4.9 adapter
     - CLI and Simulation workspace (polynomial Q2)
     - 50 affine cases, FieldCraft h0, replayed native through cut and its chamfered successor, and regular nine-parent sharp pocket
     - Rational Q2 C0 with compatible patch gauges and complete interfaces. The native chamfer uses a polynomial Q2 field on the original NURBS geometry.
   * - `Native mechanical Simulation workspace <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/s57-simulation/README.md>`_
     - Integrated
     - Revision-bound desktop companion
     - SolidCraft 0.63, plugin 0.6.18
     - Edited five-parent filleted pocket in Rust; drilled part with three engines
     - Complete semantic face groups, homogeneous isotropic material, constant traction. External engines require supported regular maps. Results opens the current study in FieldCraft 0.10.1. ParaView and the original VTU are available.
   * - `Circular pocket floor chamfer <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/circular-pocket-floor-chamfer.md>`_
     - Integrated
     - Native exact conical chamfer
     - Deep circular rim of compact pockets
     - Connected native corpus and opening-fillet replay
     - Positive radial and axial setbacks with clearance. Five persistent parents. A single verified arc selects the circular design edge.

.. capabilities-end

The registry is the maintained source for the README, project home and this
chapter. Run ``python3 scripts/sync_public_overview.py --write`` after changing
it, and ``make check-docs-status`` to detect stale generated copies. The
capability descriptions report the evidence and limits recorded for the
stated source revision; they do not promote experimental branches.
