Technical reference
===================

For the shared revision start with :doc:`shared-volume`. It names the
constructors, result fields, file ownership and refusals. Look up a
:doc:`supported class <current-capabilities>` or a :doc:`CLI input <catalog>`.
For the derivation of the weak form see :doc:`cad-to-iga`. For the earlier
immersed controls see :doc:`field-contract` and :doc:`atlas-protocol`.

.. container:: atlas-index

   .. container:: atlas-card

      .. image:: images/c5-solid.png
         :alt: Curved hexahedra surrounding two intersecting cuts
         :target: shared-volume.html

      :doc:`Shared revision <shared-volume>`

      One set of parents for STEP and fitted integration.

   .. container:: atlas-card

      .. image:: images/shared-volume.png
         :alt: Section maps and stations of a blind recess
         :target: certified-sweeps.html

      :doc:`Straight sweep <certified-sweeps>`

      Trace a wall through a floor and check derivative sharing.

   .. container:: atlas-card

      .. image:: ../_static/atlas/material-partition.svg
         :alt: Three partitions of one material domain
         :target: cad-to-iga.html

      :doc:`From CAD to IGA <cad-to-iga>`

      Geometry contracts, singularities and physical spline fields.

   .. container:: atlas-card

      .. image:: ../_static/atlas/variable-speed-join.svg
         :alt: Fitted and required slopes on an artificial join
         :target: field-contract.html

      :doc:`Fitted or immersed? <field-contract>`

      Compare the same two cuts with FEM before and after THB.

   .. container:: atlas-card

      .. image:: composition-map.svg
         :alt: A material point follows a shared envelope
         :target: composed-volumes.html

      :doc:`Composed volumes <composed-volumes>`

      Why a fixed box can hide a changed fillet.

   .. container:: atlas-card

      .. image:: ../_static/atlas/edge-jets.svg
         :alt: Transverse directions on three joins
         :target: edge-continuity.html

      :doc:`Selective continuity <edge-continuity>`

      Decide where two patches can share a gradient.

   .. container:: atlas-card

      .. image:: ../_static/atlas/maps.svg
         :alt: Tensor maps
         :target: geometry.html

      :doc:`Tensor maps <geometry>`

      How a regular grid bends inside a volume.

   .. container:: atlas-card

      .. image:: ../_static/atlas/circle.svg
         :alt: Rational curves
         :target: exact-arithmetic.html

      :doc:`Rational curves <exact-arithmetic>`

      Two ways to trace one quarter circle.

   .. container:: atlas-card

      .. image:: ../_static/atlas/crossing.svg
         :alt: Boolean cuts
         :target: operations.html

      :doc:`Boolean cuts <operations>`

      Find the shared void of two cylinders.

   .. container:: atlas-card

      .. image:: ../_static/atlas/coupling.svg
         :alt: Interfaces
         :target: exact-interfaces.html

      :doc:`Interfaces <exact-interfaces>`

      Follow a T-junction into the field space.

   .. container:: atlas-card

      .. image:: ../_static/atlas/cross.png
         :alt: Crossed tools
         :target: crossed-mechanics.html

      :doc:`Crossed tools <crossed-mechanics>`

      See where the wing meets the core.

   .. container:: atlas-card

      .. image:: ../_static/atlas/basis.svg
         :alt: Spline bases
         :target: spline-fields.html

      :doc:`Spline bases <spline-fields>`

      Compare single and double knots.

   .. container:: atlas-card

      .. image:: ../_static/atlas/classes.svg
         :alt: Singular maps
         :target: singular-maps.html

      :doc:`Singular maps <singular-maps>`

      Locate rank loss and choose a rule.

   .. container:: atlas-card

      .. image:: ../_static/atlas/duffy.svg
         :alt: Duffy integration
         :target: ../explanation/singular-maps.html

      :doc:`Duffy integration <../explanation/singular-maps>`

      Inspect the quadrature near one rail.

   .. container:: atlas-card

      .. image:: ../_static/atlas/magnitude.png
         :alt: Pocket study
         :target: ../tutorials/compact-pocket.html

      :doc:`Pocket study <../tutorials/compact-pocket>`

      Replay a native history and solve it.

.. rubric:: Mechanical example

.. figure:: ../_static/atlas/bracket.png
   :class: atlas
   :alt: An L bracket with one bore on each wing and a curved internal corner.

   FieldCraft bracket, sampled from ten rational blocks. Orange marks both bore walls and the inside fillet. See :doc:`analysis` for the mechanical study.

.. rubric:: Chapter directory

.. toctree::
   :maxdepth: 1
   :caption: Construction and exchange

   shared-volume
   current-capabilities
   certified-sweeps
   native-feature-history
   kernel-philosophy
   catalog
   construction
   geometry
   composed-volumes
   operations
   solidcraft-plugin
   fieldcraft-plugin

.. toctree::
   :maxdepth: 1
   :caption: Mechanics and verification

   cad-to-iga
   singular-maps
   edge-continuity
   automatic-continuity
   interface-fields
   continuity-experiments
   spline-fields
   analysis
   crossed-mechanics
   fitted-bending
   solver-design
   verification

.. toctree::
   :maxdepth: 1
   :caption: Immersed controls and earlier fitted comparisons

   field-contract
   atlas-protocol

The `Rust crate reference <../api/solidcraft_trivariate/index.html>`_ contains
the public modules, type definitions, methods and function signatures from
this revision.

The `native coverage inventory <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/native-coverage.md>`_
identifies the Rust entry points, the publication drivers and the independent
oracles used to qualify them.
