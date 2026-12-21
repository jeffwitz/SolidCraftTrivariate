SolidCraft Trivariate
=====================

.. image:: reference/images/c5-native.png
   :alt: The same curved hexahedra seen from outside and from the two intersecting openings. Open the construction sequence.
   :class: manual-hero
   :target: explanation/construction.html

Build one solid for CAD and isogeometric analysis (IGA). Keep its cells
regular as the design changes. Refine the fitted displacement field
without rebuilding the solid.

**Current scope:** straight sweeps with at most one top cut, and one
opt-in family of crossing cubic cuts with an outer fillet and a side
chamfer. For other parts, :doc:`check the available native or immersed
routes <how-to/choose-route>`. There is no automatic fallback.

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
  :doc:`the cell shapes <explanation/regular-maps>`,
  :doc:`the radius edit <explanation/round-and-reuse>` and
  :doc:`the fitted field <explanation/fitted-thb>`.
  :doc:`More questions <explanation/index>`.
* **Reference · Check a contract**
  :doc:`Find the geometry, files and result keys <reference/shared-volume>`,
  :doc:`supported operations <reference/current-capabilities>` or
  :doc:`mathematical details <reference/index>`.

Follow one fillet from sketch to stress
----------------------------------------

#. **Build the material.** The :doc:`two intersecting cuts
   <explanation/construction>` leave narrow passages. Fit curved cells
   around the openings, then save them as NURBS volumes. Their outside
   faces supply CAD. Their interiors supply the maps for mechanics.
#. **Check shape, not just size.** In the compiled sweep and crossing,
   the Jacobian on each closed unit span must have a positive determinant
   and a spectral condition number at most 50. :doc:`Two cells with the same volume
   <explanation/regular-maps>` show why both tests matter.
#. **Change the radius.** :doc:`Move the neighbours
   <explanation/round-and-reuse>` before considering a different topology.
   Recheck coverage, shape, oriented faces and design identities. Keep the
   saved revision if the edit cannot be certified.
#. **Resolve the stress.** :doc:`Refine the fitted displacement field
   <explanation/fitted-thb>` on the **original** revision. This time the
   geometry stays fixed. The field has its own coefficients and tests.
   A good geometry alone does not establish stress accuracy.

.. figure:: reference/images/c5-extraction.png
   :class: plate
   :alt: Same opening intersection at two resolutions. Parent outlines on the left and extracted spans on the right.

   The red curve is the same in both views. The fine grid is already
   in the saved volume. Extracting it does not fit a new mesh to a skin.

Have a different input? :doc:`Choose a route <how-to/choose-route>`
before solving. A boundary alone does not supply these volume maps.
See :doc:`immersion and B-reps <explanation/immersion>` for how a
separate field can use material integration rather than fitted coordinates.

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
