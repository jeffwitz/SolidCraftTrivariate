Explanation
===========

What should change when a fillet shrinks? Its contacts must move, but
neighbouring cells can often stay connected. What should change when
the stress varies rapidly? The displacement field, not the CAD model.
Follow these two changes on the same part.

.. toctree::
   :maxdepth: 1
   :caption: From the sketch to a fitted field

   construction
   regular-maps
   round-and-reuse
   fitted-thb

.. figure:: ../reference/images/c5-extraction.png
   :class: plate
   :alt: Parent boundaries and individual span edges on the cut walls of one native revision.

   **64 parents, 6,574 curved cells.** The neighbours have not changed
   between the drawings. On the right each knot span is visible. The red
   curve belongs to the design, not to the field.

What is being counted?
-----------------------

A **parent** stores a rational volume. A **cell** here is a restriction
of that volume to one span. A **field span** is where we evaluate one
piece of the displacement approximation. At L0 there is one per cell.
At L3 the example has **49,218 field spans** but still 6,574 geometric
cells. A **free component** is an independent displacement coefficient
after coupling and constraints. It need not belong to a single span.

Why retain a source face after refinement?
------------------------------------------

A traction is prescribed on a face of the designed part. Refining a field
may split its integration domain into many leaf faces. Without the mapping
back to the named face, a solver could integrate a different load after each
edit. The named area must remain the union of the loaded leaf faces,
without gaps or duplicate tractions. Compare the integrated resultant
with the known load in :doc:`../tutorials/first-volume`.

For the design decisions see :doc:`../reference/kernel-philosophy`.
For the equations and proof domains see :doc:`../reference/cad-to-iga`.

.. toctree::
   :maxdepth: 1
   :caption: Other inputs and applications

   plugin-boundaries
   immersion
