Current capabilities
====================

Snapshot: 9 December 2026. Main is assessed at ``4b18dac``; the
S4.4 native blind-pocket demonstration is a separate, unmerged
`review candidate <https://github.com/jeffwitz/SolidCraftTrivariate/tree/78ea9c25089febc319b97990389af2b90202ff0d>`_.
A library capability is not automatically a qualified host operation.
Headless acceptance is not desktop GUI acceptance. A geometric certificate
is not an IGA convergence proof.

.. list-table::
   :header-rows: 1
   :widths: 23 19 21 37

   * - Capability
     - Kernel / integration
     - SolidCraft
     - Scope
   * - Native extrusion
     - Integrated
     - Qualified native path
     - Admitted sketch/recipe families; no universal sketch arrangement.
   * - Prepared fillets and chamfers
     - Integrated
     - Qualified, bounded scope
     - Vertical edges and complete cap contours; not all partial or interacting rims.
   * - Circular through cut / replay
     - Integrated
     - Qualified D10 headless path
     - Local replacement or explicitly certified section rebuild.
   * - Native feature history
     - Integrated
     - Qualified, bounded scope
     - Immutable sidecar, replace/replay, atomic refusal; no universal feature tree.
   * - Exact STEP boundary
     - Integrated
     - Qualified on published corpus
     - Sewing and orientation; S4.4 adds partial-region extraction fix on review branch.
   * - Compact circular blind pocket
     - S4.4 review
     - Isolated-stock headless
     - Five parents first; nine-parent certified fallback; connected kernel path only.
   * - Pocket opening treatment / depth replacement
     - S4.4 review
     - Isolated-stock headless fillet
     - Connected-body plugin and desktop GUI remain unqualified.
   * - Compact support of cap edits
     - Experimental in main
     - Not qualified
     - Opt-in field pilot; automatic band selector on separate review branch.
   * - Linear elasticity / higher continuity / THB
     - Integrated, named studies
     - FieldCraft, named jobs
     - Separate analysis qualification; no general IGA solver coverage.
   * - IGA on singular compact pocket
     - Separate research branch
     - Not qualified
     - One Rust-generated witness; M1/M3 pass, Duffy reference converges; not general.

Evidence
--------

* `Main status at 4b18dac <https://github.com/jeffwitz/SolidCraftTrivariate/blob/4b18dac7d505254195e0f63120e79c419f67c7e6/docs/STATUS.md>`_.
* `S4.4 closeout <https://github.com/jeffwitz/SolidCraftTrivariate/blob/78ea9c25089febc319b97990389af2b90202ff0d/docs/reviews/2026-12-09-s4-4-pocket-closeout/README.md>`_ and its
  `headless acceptance source <https://github.com/jeffwitz/SolidCraftTrivariate/blob/78ea9c25089febc319b97990389af2b90202ff0d/scripts/headless_plugin/blind_pocket.py>`_.
* `Compact pocket IGA study <https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/night-pocket-iga>`_.
* :doc:`proof-contract`, :doc:`native-feature-history`, and
  :doc:`verification`.

The overview registry is ``docs/site/capabilities.json``. When publishing
a new revision, update this snapshot and the public overview together. Do
not move a review-branch capability into the main column until integration
has actually occurred.
