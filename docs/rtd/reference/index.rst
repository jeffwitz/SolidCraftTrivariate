Technical reference
===================

Start with the :doc:`saved revision <shared-volume>` or check a
:doc:`supported class <current-capabilities>`. For the mathematics
follow :doc:`cad-to-iga` from the saved maps to the displacement field.

.. figure:: images/revision.svg
   :class: plate
   :alt: Ordered operations give one certified revision, with separate paths to the boundary and the fitted study.

   Read the two branches from the same NURBS volumes. Export restricts
   the exterior. Analysis uses the interiors too. Check the
   :ref:`closed-span bounds <regular-span-certificate>` before assembly.

.. rubric:: Illustrated topics

.. container:: atlas-index

   .. container:: atlas-card

      .. image:: images/c5-native.png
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

      .. image:: images/c5-extraction.png
         :alt: Boundaries of parents compared with extracted knot spans
         :target: cad-to-iga.html

      :doc:`From CAD to IGA <cad-to-iga>`

      Distinguish sharing the volume from sharing the basis.

   .. container:: atlas-card

      .. image:: ../_static/atlas/scale-and-shape.svg
         :alt: Equal volumes, different distortion
         :target: cad-to-iga.html#regular-span-certificate

      :ref:`Closed-span bounds <regular-span-certificate>`

      Check orientation and conditioning in local coordinates.

   .. container:: atlas-card

      .. image:: images/round-transport.png
         :alt: A moving round and redistributed intervals along its contacts
         :target: ../explanation/round-and-reuse.html

      :doc:`Protected radius edit <../explanation/round-and-reuse>`

      Distinguish an oriented match from reusable stiffness entries.

   .. container:: atlas-card

      .. image:: images/c5-pressure-l3.png
         :alt: Refined spans and sampled wall stresses on the same saved volume
         :target: ../explanation/fitted-thb.html

      :doc:`Fitted THB <../explanation/fitted-thb>`

      Follow a refined displacement field on fixed CAD volumes.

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

      .. image:: images/through-plate.png
         :alt: Loaded plate, intervals around a bore and calculated displacement
         :target: ../tutorials/first-volume.html

      :doc:`Check a resultant <../tutorials/first-volume>`

      Relate the loaded area to the support reaction.

.. rubric:: Chapter directory

.. toctree::
   :maxdepth: 1
   :caption: Construction and exchange

   shared-volume
   current-capabilities
   certified-sweeps
   kernel-philosophy
   native-feature-history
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
   :caption: Immersed analysis

   physical-splines

.. toctree::
   :maxdepth: 1
   :caption: Specialist appendix · polynomial Rust field only

   ../explanation/singular-maps
   singular-maps

The `Rust crate reference <../api/solidcraft_trivariate/index.html>`_ contains
the public modules, type definitions, methods and function signatures from
this revision.

The `native coverage inventory <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/native-coverage.md>`_
identifies the Rust entry points, the publication drivers and the independent
oracles used to qualify them.
