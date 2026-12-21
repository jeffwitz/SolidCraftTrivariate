SolidCraft Trivariate
=====================

.. image:: reference/images/c5-native.png
   :alt: The same curved hexahedra seen from outside and from the two intersecting openings. Open the construction sequence.
   :class: manual-hero
   :target: explanation/construction.html

From the sketch to the stress field. Follow one design through a cut, a
fillet edit and a solve. See which volumes move, which faces still meet
and which integrals can be kept.

Choose a route
--------------

* **Tutorials · Learn by doing**
  :doc:`Load a perforated plate <tutorials/first-volume>` without a CAD host,
  then :doc:`shrink a fillet <tutorials/crossing>`.
  :doc:`All lessons <tutorials/index>`.
* **How-to · Complete a task**
  :doc:`Choose a solver for your files <how-to/choose-route>`,
  :doc:`connect SolidCraft and FieldCraft <how-to/solidcraft-fieldcraft>`
  or :doc:`diagnose a refusal <how-to/index>`.
* **Explanation · Understand the construction**
  :doc:`Follow the illustrated cuts <explanation/construction>`,
  :doc:`the deformation <explanation/round-and-reuse>` and
  :doc:`the fitted field <explanation/fitted-thb>`.
  :doc:`More questions <explanation/index>`.
* **Reference · Check a contract**
  :doc:`Find the geometry, files and result keys <reference/shared-volume>`,
  :doc:`supported operations <reference/current-capabilities>` or
  :doc:`mathematical details <reference/index>`.

One design, two views of the same volume
----------------------------------------

The sketches and ordered operations say **what to build**. On the shared
paths the compiler saves the resulting solid as a set of rational spline
volumes. A CAD viewer receives its boundary. The solver integrates inside
those same volumes. Neither needs to infer the interior from triangles.

.. figure:: reference/images/revision.svg
   :alt: The full design produces a certified volume. Oriented boundary faces go to STEP; exact span restrictions go to the fitted field. Neither output feeds the other.

   Read the two arrows out of the revision separately. A new load needs a
   new study, not a new solid. A new radius needs a new certified revision,
   not necessarily new neighbours.

**Have a simple extrusion?** Start with the :doc:`straight sweep
<reference/certified-sweeps>`. **Have two cuts that meet?** The part
above, called **C5**, has a through hole, a blind side opening,
an outer fillet and an entrance bevel. Its :doc:`shared profile
<tutorials/shared-study>` is opt-in. It does not accept arbitrary shapes.

**Have a boundary model instead?** :doc:`Immersion and B-reps
<explanation/immersion>` explains the separate background field, existing
controls and limits of surface-only input. A refused shared study never
silently changes method.

.. toctree::
   :hidden:
   :maxdepth: 2

   tutorials/index
   how-to/index
   explanation/index
   reference/index

Explore the `interactive geometry gallery <https://jeffwitz.github.io/SolidCraftTrivariate/>`_,
`Rust API <api/solidcraft_trivariate/index.html>`_ and :doc:`command catalogue
<reference/catalog>`. For work on the repository, start with the
`current decisions and active contracts <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/STATUS.md>`_.
Use the :doc:`manual build instructions <how-to/index>` for an offline copy.
