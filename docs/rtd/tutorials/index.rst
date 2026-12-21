Tutorials
=========

Start from a full checkout. Run commands from its root, in order, in one
Bash session **per lesson**. Keep assertions enabled and stop on errors.
Use fresh output directories. A STEP viewer is optional for the first two.

Learn the shared volume
------------------------

.. container:: atlas-index

   .. container:: atlas-card

      .. image:: ../reference/images/through-plate.png
         :alt: Drilled plate, four spans through the thickness, and solved displacement
         :target: first-volume.html

      :doc:`1 · Predict a reaction <first-volume>`

      Rust and Python. Solve a drilled plate and check the loaded area.

   .. container:: atlas-card

      .. image:: ../reference/images/round-transport.png
         :alt: A moving circle and the adjacent straight intervals
         :target: crossing.html

      :doc:`2 · Edit a round <crossing>`

      Python. Reopen C5, change its radius and compare oriented faces.

   .. container:: atlas-card

      .. image:: ../reference/images/c5-pressure-l0.png
         :alt: L0 spans and von Mises stresses on the exposed cut walls
         :target: shared-study.html

      :doc:`3 · Read a fitted study <shared-study>`

      Continue from lesson 2. Solve the original revision without a window
      and check the archive. Requires MKL and the adapted FieldCraft CLI.

.. toctree::
   :maxdepth: 1
   :hidden:

   first-volume
   crossing
   shared-study

Explore a specific question
----------------------------

* How can five design parents give thirteen integration cells? Replay the
  :doc:`compact-pocket` exercise with the certified C⁰ field.
* Can I recover the original knots? Try the :doc:`curved strip <strip>`
  with the Rust CLI and a small prescribed THB hierarchy.
* How do I build a **linked** sketch in the ordinary desktop? Follow
  :doc:`pocket-study`. Its later comparisons are recorded studies.
* What if two numerical solutions agree but are both wrong? Run the
  :doc:`torsion experiment <shaft>` with a known solution.

.. toctree::
   :maxdepth: 1
   :hidden:

   compact-pocket
   strip
   pocket-study
   shaft

.. rubric:: Archived workstation only

.. toctree::
   :maxdepth: 1

   solidcraft-plugin
