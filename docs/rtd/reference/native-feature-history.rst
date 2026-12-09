Native feature history and replay
=================================

A volumetric CAD feature is a semantic geometric request, not a particular
set of control points or an imported STEP face ordinal. SolidCraft supplies
sketches, attached-face selections, timeline operations and display. The
native kernel owns the constructed material, the volume maps and their
geometric obligations.

.. figure:: ../../site/illustrations/construction-tree.svg
   :alt: Rectangle sketch, native extrusion, attached circular sketch, pocket, opening fillet, and replay after depth replacement.

   Analytic construction-tree illustration of the isolated S4.4 review
   witness. The branch is not integrated into main at the dated snapshot.
   The arrows describe dependencies and application order, not multiple
   simultaneous physical solids. The sharp and rounded opening rims are
   shown with equally scaled enlarged details. Orange identifies material
   removed by the fillet; the bottom of the pocket remains flat.

Three distinct representations
-------------------------------

* A **design definition**: authored sketches, persistent face lineage,
  ordered typed native operations and dimensional parameters.
* A **certified native body**: persistent rational trivariate parents,
  interfaces and design-boundary regions. Knot spans and Bézier cells
  are derived views of these parents.
* A **host boundary**: a STEP presentation derived from the native body.
  It is used for picking and tessellation, but does not encode the interior
  volume maps.

The main branch integrates typed cap treatments and circular through cuts.
``NativeHistory`` replays the suffix after replacement of an earlier
operation; ``NativeFeature`` stores an immutable, content-addressed
``native_feature_v1`` sidecar and the STEP carries a
``native_feature_ref_v1`` reference. Unsupported requests refuse rather
than publishing a partial model. Some older recipes and operands retain
their distinct historical contracts.

The S4.4 review witness
-----------------------

The candidate extends this contract with the ``blind_pocket`` operation.
A circle of radius 1 mm is attached to the top of an 8 x 8 x 5.25 mm
extrusion. The depth changes from 1.5 to 2 mm; the opening fillet is
replayed. The resulting body digest matches direct construction at the
new depth, followed by the same fillet.

.. figure:: ../../site/illustrations/pocket-opening.svg
   :alt: Parallel projection, exact-proportion axial section and magnified quarter-circle detail of the opening fillet.

   Analytic illustration, not a kernel output rendering. The source script
   sets the fillet radius to 1/16 mm (0.0625 mm). The closeout prose says
   0.25 mm; the illustration follows the executable acceptance input.
   The enlarged detail preserves equal radial and axial scales.

.. figure:: ../../site/illustrations/compact-pocket.svg
   :alt: Four annular parents and a five-part or one-part central fill beneath a circular pocket floor.

   Schematic cross-section below the pocket floor. The compact fill is
   nominal when certified. The regular construction remains a fallback.
   Singular parametric corners are not design edges.

The current candidate has isolated-stock headless acceptance, including
replacement, replay, Undo/Redo, save/reopen and independent STEP readback.
The connected kernel path is qualified on its stated class; connected
SolidCraft and GUI acceptance remain open. No unrestricted Boolean,
arbitrary feature replacement, or general analysis admissibility is
claimed.

See `the qualification report <https://github.com/jeffwitz/SolidCraftTrivariate/blob/78ea9c25089febc319b97990389af2b90202ff0d/docs/reviews/2026-12-09-s4-4-pocket-closeout/README.md>`_, the
`executable witness <https://github.com/jeffwitz/SolidCraftTrivariate/blob/78ea9c25089febc319b97990389af2b90202ff0d/scripts/headless_plugin/blind_pocket.py>`_, and :doc:`current-capabilities`.

The diagrams in this chapter are authored SVG educational illustrations in
``docs/site/illustrations``, separate from the generated construction-guide
figure manifest. Their dimensional example is tied to the acceptance script.
