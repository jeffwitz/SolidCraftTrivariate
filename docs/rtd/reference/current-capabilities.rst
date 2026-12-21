Current capabilities
====================

Start with the **compiled straight sweep** or **shared crossing**.
Both require :ref:`regular-span-certificate`. Compare the
:doc:`saved geometry and field identifiers <shared-volume>` before using
a result from another row.

.. figure:: images/c5-extraction.png
   :class: plate
   :alt: Same cut walls with parent boundaries on the left and exact span edges on the right.

   The shared crossing stores the parents on the left. The solver uses
   the spans on the right. Regularity is certified on each of those
   spans, not inferred from the number of parents.

The table below is generated from ``docs/site/capabilities.json``. It keeps
library availability, SolidCraft integration, evidence and geometric scope
separate. A library capability is not automatically a qualified host
operation. Headless acceptance is not desktop GUI acceptance. A geometric
certificate is not an IGA convergence proof.

.. capabilities-start

Implementation snapshot: main ``ec3b4f1e3739a780597a1ff1ddadba2b42bc3131``; status dated ``2026-12-21``.

.. list-table::
   :header-rows: 1
   :widths: 17 12 12 16 18 25

   * - Capability
     - Status
     - Library
     - SolidCraft
     - Qualification
     - Scope and limits
   * - `Compiled straight sweep <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/canonical-sweeps.md>`_
     - Opt-in storage
     - Rust compiler and solver
     - CLI; distinct from automatic preparation
     - Through plate and blind pocket, STEP and exact span readback
     - One complete untreated extrusion with at most one top cut. Closed spans: det J > 0, κ₂(J) ≤ 50. Rational section and C¹ on compatible axial runs.
   * - `Protected core insertion <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/local-cavity.md>`_
     - Opt-in
     - Local removal from a compiled core
     - CLI
     - Generated core and collar checks
     - Retain the exterior. A non-level floor needs the volumetric field. No arbitrary cut through a multi-parent stock.
   * - `Shared crossing: CAD, STEP and fitted THB <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/canonical-crossing.md>`_
     - Opt-in
     - Wide native reader and fitted worker (Python required)
     - Matched signed profile only
     - Stored span replay, STEP checks and revision-bound studies
     - Through and blind cubic cuts with separated turns, upper outer round and equal side bevel. Closed spans: det J > 0, κ₂(J) ≤ 50. C⁰ macro traces, L0–L3.
   * - `Oriented edit correspondence <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/crossing-connectivity.md>`_
     - Diagnostic
     - Independent face pairing
     - Offline comparison
     - Generated complexes and renumberings
     - Separate logical contacts from the complete labelled cell complex. Matching counts do not prove correspondence.
   * - `Protected outer radius edit <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/protected-rim-layout.md>`_
     - Shared profile
     - Reference layout and diagonal transport
     - Dedicated SolidCraft and FieldCraft editors
     - Generated edits and two independent edits of C5
     - Re-certify the existing layout or refuse. No guaranteed radius interval or automatic repartition.
   * - `Reuse of fitted assembly <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/shared-thb-assembly.md>`_
     - Opt-in
     - Local integrated products and sparse assembly
     - Dedicated worker, off by default
     - Cold and cached matrix and load checks
     - Requires matching dependencies, not only geometry. No numerical factorization or solution reuse.
   * - `Physical spline field <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/physical-grid.md>`_
     - Separate method
     - Immersed Q2 on eligible native geometry
     - Ordinary automatic route after sweep eligibility; explicit physical refinement
     - Uniform and hierarchical native studies
     - A background field still requires audited material integration. Not arbitrary STEP import.
   * - `B-rep immersion control <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/rtd/explanation/immersion.rst>`_
     - Research comparison
     - Surface-flux moments
     - No general desktop importer
     - Reconstructed crossing B-rep from source sketches
     - Named control on a triangulated boundary. Not an automatic fallback for a refused construction.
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
     - Integrated, bounded profile
     - Native section and transverse operators
     - Rectangular stock with supported sketch attachments
     - Saved desktop lateral cut with four cubic splines; STEP readback
     - Single certified closed contour. Side cuts admit separable stock and a bounded rectangular crossing of a circular pocket wall and floor. For a separated pair of cubic projections see the dedicated shared crossing. No general spline Boolean.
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
     - Sewing, orientation and partial-region extraction; native parents unchanged. For compact crossing exchange see the separate bounded reduction.
   * - `Circular blind pocket <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/circular-blind-pocket.md>`_
     - Integrated
     - Available
     - Isolated GUI; connected headless witness
     - 50 generated quadrilateral prisms and named connected witness (S4.4 production tree c90090f)
     - Separate compact construction: five parents or a regular nine-parent fill. Single-span targets only.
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
     - Uniform h only; plan.max_cells is a budget. Separate contracts for selective continuity, external engines and fitted THB.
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
     - Reviewed on SolidCraft 0.63 with plugin 0.6.18; not the shared profile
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
