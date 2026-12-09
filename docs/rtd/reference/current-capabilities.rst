Current capabilities
====================

Snapshot: 9 December 2026. Main is assessed at ``89c1078``, including
S4.4, the isolated GUI workflow and one connected headless witness.
The original S4.4 witness was ``78ea9c2``.
A library capability is not automatically a qualified host operation.
Headless acceptance is not desktop GUI acceptance. A geometric certificate
is not an IGA convergence proof.

.. capabilities-start

.. list-table::
   :header-rows: 1
   :widths: 23 19 21 37

   * - Capability
     - Kernel / integration
     - SolidCraft
     - Scope
   * - `Native extrusion <https://github.com/jeffwitz/SolidCraftTrivariate/blob/89c1078ea58447d36885259af8063320e31bcf65/docs/STATUS.md>`_
     - Integrated
     - Qualified native path
     - Admitted sketch/recipe families; no universal sketch arrangement.
   * - `Prepared fillets and chamfers <https://github.com/jeffwitz/SolidCraftTrivariate/blob/89c1078ea58447d36885259af8063320e31bcf65/docs/capabilities/embedded-edge-treatments.md>`_
     - Integrated
     - Qualified, bounded scope
     - Vertical edges and complete cap contours; not all partial or interacting rims.
   * - `Circular through cut / replay <https://github.com/jeffwitz/SolidCraftTrivariate/blob/89c1078ea58447d36885259af8063320e31bcf65/docs/capabilities/through-cut-untreated-parent.md>`_
     - Integrated
     - Qualified D10 headless path
     - Local replacement or explicitly certified section rebuild.
   * - `Native feature history <https://github.com/jeffwitz/SolidCraftTrivariate/blob/89c1078ea58447d36885259af8063320e31bcf65/docs/decisions/2026-12-07-typed-native-operations.md>`_
     - Integrated
     - Qualified, bounded scope
     - Immutable sidecar, replace/replay, atomic refusal; no universal feature tree.
   * - `Exact STEP boundary <https://github.com/jeffwitz/SolidCraftTrivariate/blob/89c1078ea58447d36885259af8063320e31bcf65/docs/reviews/2026-12-09-s4-4-pocket-closeout/README.md>`_
     - Integrated
     - Qualified, bounded scope
     - Sewing, orientation and partial-region extraction; native parents unchanged.
   * - `Compact circular blind pocket <https://github.com/jeffwitz/SolidCraftTrivariate/blob/89c1078ea58447d36885259af8063320e31bcf65/docs/reviews/2026-12-09-connected-pocket-host/README.md>`_
     - Integrated
     - Isolated GUI; connected headless witness
     - Five parents first; nine-parent certified fallback; multi-span targets excluded.
   * - `Pocket opening treatment / depth replacement <https://github.com/jeffwitz/SolidCraftTrivariate/blob/89c1078ea58447d36885259af8063320e31bcf65/docs/reviews/2026-12-09-blind-pocket-depth-replacement/README.md>`_
     - Integrated
     - Isolated GUI and headless
     - Depth increase/decrease and replay; connected GUI remains unqualified.
   * - `Compact support of cap edits <https://github.com/jeffwitz/SolidCraftTrivariate/blob/89c1078ea58447d36885259af8063320e31bcf65/docs/plans/2026-12-07-s43-compact-cap-field.md>`_
     - Experimental in main
     - Not qualified
     - Opt-in field pilot; automatic band selector on separate review branch.
   * - `Linear elasticity / higher continuity / THB <https://github.com/jeffwitz/SolidCraftTrivariate/blob/89c1078ea58447d36885259af8063320e31bcf65/docs/results/continuity-followup/README.md>`_
     - Integrated, named studies
     - FieldCraft, named jobs
     - Separate analysis qualification; no general IGA solver coverage.
   * - `IGA on singular compact pocket <https://github.com/jeffwitz/SolidCraftTrivariate/tree/c6ab7759122ac55cd45cb7318f47932ebf02401e>`_
     - Separate research branch
     - Not qualified
     - One Rust-generated witness; M1/M3 pass; fixed M2 indeterminate, Duffy reference converges.

.. capabilities-end

Evidence
--------

* `Main status at 89c1078 <https://github.com/jeffwitz/SolidCraftTrivariate/blob/89c1078ea58447d36885259af8063320e31bcf65/docs/STATUS.md>`_.
* `S4.4 closeout <https://github.com/jeffwitz/SolidCraftTrivariate/blob/78ea9c25089febc319b97990389af2b90202ff0d/docs/reviews/2026-12-09-s4-4-pocket-closeout/README.md>`_ and its
  `headless acceptance source <https://github.com/jeffwitz/SolidCraftTrivariate/blob/78ea9c25089febc319b97990389af2b90202ff0d/scripts/headless_plugin/blind_pocket.py>`_.
* `Compact pocket IGA study <https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/night-pocket-iga>`_.
* `Connected host witness <https://github.com/jeffwitz/SolidCraftTrivariate/blob/89c1078ea58447d36885259af8063320e31bcf65/docs/reviews/2026-12-09-connected-pocket-host/README.md>`_ and `depth replacement <https://github.com/jeffwitz/SolidCraftTrivariate/blob/89c1078ea58447d36885259af8063320e31bcf65/docs/reviews/2026-12-09-blind-pocket-depth-replacement/README.md>`_.
* :doc:`proof-contract`, :doc:`native-feature-history`, and
  :doc:`verification`.

The overview registry is ``docs/site/capabilities.json``. When publishing
a new revision, update this snapshot and run ``python3 scripts/sync_public_overview.py --write``. Do
not move a review-branch capability into the main column until integration
has actually occurred.
