Reproducible explanatory figures
================================

The construction guide uses SVG figures generated from versioned parameters.
The figures are source-controlled explanations, so a change to an example,
a label or the palette can be reviewed and regenerated with the page.

The SVG pipeline uses Python's standard library. It does not require an image
generation service, a geometry solve or a mechanical test campaign. The output
is vector geometry and text, suitable for inspection at full size and reuse
in a presentation. Labels and colors are shared across the guide.

.. figure:: ../_static/atlas/round.svg
   :class: atlas
   :alt: A sharp corner and two alternative cuts of the same stock.

   An analytical plate. The fillet is sampled from a circular arc. The dashed outline gives the original corner. Compare with the sampled block surfaces in :doc:`analysis`.

Rebuild the shared-volume sequence
------------------------------------

For :doc:`the first lesson <../tutorials/first-volume>`, use its activated
Python environment with Matplotlib installed. This draws the section and
samples the upper surface from the solved displacement coefficients:

.. code-block:: bash

   PYTHONPATH=scripts python scripts/manual_atlas/shared_sweep.py --plate build/plate-lesson
   cp build/plate-lesson/through-plate.png docs/rtd/reference/images/

Use the :doc:`pressure lesson <../tutorials/shared-study>` at L0, Gauss
order 4. In a **fresh** ``pressure-l3`` folder repeat its preparation and
solve with ``job['order'] = 6`` and ``calculate(root, 3, root.name,
os.environ['FC'])``. Both studies must use the original C5 revision, not
the edited radius. Do not copy a receipt between folders.

``scripts/manual_atlas/shared_study.py`` verifies each archive, the load,
the material and the common revision. It replays the saved construction
in memory and compares the extracted geometry digest with both receipts.
The committed views use the nominal inputs at kernel revision ``ec3b4f1e``
(revision digest prefix ``6eb7e3e18cca``, geometry ``a28ec0f337f3``).

* ``c5-native`` and ``c5-extraction`` evaluate the exposed restrictions
  from the saved 64 parents. In the parent view, draw only changes of
  parent or design surface. The companion view draws all exposed span
  edges. Both use the same camera. Edge filtering is for display, not
  an incidence test.
* ``c5-pressure-l0`` and ``c5-pressure-l3`` use the saved coefficients
  in ``solution.npz`` and the fitted basis on the re-extracted maps.
  The stress panels sample the face limit from each incident material
  cell on a 16 × 16 midpoint grid in face coordinates. Colours saturate
  at 8 MPa. Neither the pixels nor this sampling grid are field DOFs.
* ``c5-sketch``, ``c5-turns`` and ``c5-edges`` are geometric diagrams
  from ``article/Figure`` (02, 04, 05). They explain sections and
  contacts, not the saved partition. The straight-sweep reference uses
  its own sections and analytical test (11, 12).

The :doc:`radius diagram <../explanation/round-and-reuse>` is generated
separately. ``scripts/manual_atlas/native_plates.py`` reads the nominal
history, evaluates the rational meridians and extracts the end stations
of one short rim at both radii. The red strip is a **counterfactual**:
only the endpoints move. It is not the output of a successful edit.
``images/revision.svg`` is a hand-drawn data-flow diagram, not a plot.

For an optional refresh, use the Python environment from
:doc:`../tutorials/crossing` and install Poppler's ``pdftoppm``. From
the checkout root:

.. code-block:: bash

   python -m pip install matplotlib pillow vtk
   export PYTHONPATH="$PWD:$PWD/scripts:$PWD/scripts/experiments/recipe_hex:$PWD/scripts/experiments/recipe_field:$PWD/scripts/experiments"
   export MPLBACKEND=Agg
   python scripts/manual_atlas/native_plates.py
   python scripts/manual_atlas/shared_study.py build/cross-lesson/{pressure,pressure-l3}

VTK needs an OpenGL context. Inspect the :doc:`construction
<../explanation/construction>` and :doc:`field <../explanation/fitted-thb>`
pages at page width and full size. In ``round-transport.png`` the first
intervals read 3.51, 5.00 and 3.74 mm. The ordinary manual build consumes
only committed illustrations and needs no solver or graphics stack.

Mathematical plates and sampled models
-----------------------------------------

The companion atlas under ``_static/atlas/`` uses three sources.

* ``scripts/manual_atlas/plates.py`` evaluates analytical examples and the
  published S5.6 matrix sensitivity data. The ordinary figure targets
  regenerate and check these SVGs with the Python standard library.
  For :doc:`../explanation/regular-maps`, ``scale_and_shape`` draws three
  diagonal maps at one scale. It derives each determinant and ratio from
  the same three rational lengths that define the cell.
* ``scripts/manual_atlas/models.py`` evaluates tensor Bernstein products
  on the gallery's homogeneous controls and the S2 crossed-tool union.
  It divides by weight after summation. The camera fits each object
  independently. These are sampled views, not dimensional drawings.
* ``scripts/manual_atlas/study.py`` clips the archived Rust visualization
  grid at y = 5 mm. It retains cell stresses and interpolates nodal
  displacement magnitudes for display. It never solves a new problem.

To refresh the committed raster views on a workstation with VTK, NumPy,
Pillow and an OpenGL context, run from the repository root:

.. code-block:: sh

   cargo build --locked --bin solidcraft-trivariate
   python3 scripts/manual_atlas/models.py
   python3 scripts/manual_atlas/study.py

Review the rendered faces and color scales before committing the images.
Graphics backends may differ in antialiasing. A normal manual build uses
the committed PNGs and requires no rendering stack.

What is authoritative?
-----------------------

.. list-table::
   :class: kernel-contract-table
   :header-rows: 1
   :widths: 35 65

   * - File or directory
     - Role
   * - ``docs/rtd/_figure_sources/kernel-figures.json``
     - Editable figure parameters, labels, palette and explanatory scope
   * - ``scripts/generate_kernel_figures.py``
     - Reproducible generation and byte-for-byte freshness check
   * - ``scripts/kernel_figures/``
     - Shared SVG primitives and topic renderers
   * - ``docs/rtd/_static/kernel-figures/*.svg``
     - Generated figures included in the reference pages
   * - ``docs/rtd/_static/kernel-figures/manifest.json``
     - Generated metadata connecting the figure outputs to their inputs
   * - ``docs/rtd/reference/*.rst``
     - Explanation, alt text, caption, admitted class and supporting evidence

The JSON is an illustration input. It is not a new native kernel model format.
The manifest records reproducibility of the drawings; it is not a geometric
certificate or an analysis result.

Inspect the `rendered manifest <../_static/kernel-figures/manifest.json>`_,
the `editable inputs <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/rtd/_figure_sources/kernel-figures.json>`_
and the `generator <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/scripts/generate_kernel_figures.py>`_
to follow a figure back to its source.

Regenerate or check
--------------------

From the repository root:

.. code-block:: sh

   python3 scripts/generate_kernel_figures.py --list
   make docs-figures
   make check-docs-figures

The first command lists the figure identifiers. Generation writes the SVG
assets and manifest. Check mode renders the expected outputs in memory and
fails if tracked files differ. It does not overwrite a stale asset to hide
the mismatch.

For a first complete manual build, install the documented Sphinx requirements
and run:

.. code-block:: sh

   python3 -m venv .venv
   .venv/bin/pip install -r docs/rtd/requirements.txt
   make docs SPHINXBUILD=.venv/bin/sphinx-build

That command prepares the CLI-derived catalogue and Rust API, regenerates the
figures, builds the HTML and checks local navigation. After those inputs
exist, a prose or diagram edit can use the shorter loop:

.. code-block:: sh

   make docs-figures
   make docs-html SPHINXBUILD=.venv/bin/sphinx-build

``docs-html`` checks figure freshness and builds the manual using the existing
catalogue and API inputs. Re-run ``make docs`` when kernel command inventory,
recipes or API sources change. A documentation edit does not by itself require
a replay of the entire geometry corpus.

How a page uses its figure
--------------------------

Use a normal Sphinx figure directive, with an informative alternative text
and a caption that states the scope:

.. code-block:: rst

   .. figure:: ../_static/kernel-figures/embedded-edge.svg
      :target: ../_static/kernel-figures/embedded-edge.svg
      :alt: The same five section parents before and after rounding one corner.
      :figclass: kernel-figure

      Schematic of a prepared section. Parent identities stay fixed;
      the figure does not certify a general polygonal construction.

Select the HTML image to open it at its native vector size. The written
explanation and alt text must remain useful when a reader cannot distinguish
colors or view the image.

Add or change a feature explanation
------------------------------------

1. Decide the question the page must answer: what changes, what is preserved,
   and what must be proved.
2. Choose a small mathematical example and record its parameters in the
   illustration input. Avoid unlabeled measured-looking numbers.
3. Reuse shared drawing primitives and the existing palette. Add a renderer
   only when the new geometry cannot be expressed by an existing one.
4. Register the output with its identifier, description and source pointers.
   Use semantic names, not an anonymous image number.
5. Link the page to the actual constructor, certificate, capability contract
   and evidence. State whether the operation is integrated, experimental or
   not yet admitted.
6. Regenerate, run the freshness check, build the manual and visually inspect
   the changed figure. Test the figure at page width as well as native size.
7. Commit the parameter change, renderer change if needed, SVG, manifest and
   page together.

Drawing precision and proof precision
--------------------------------------

SVGs can use floating-point coordinates to lay out text and draw mathematical
examples. A displayed curve may be sampled for a visual polyline or drawn
with an SVG arc. Neither choice replaces the kernel's rational controls,
coefficient identities or interval bounds.

Three kinds of visual need different descriptions:

* **Conceptual diagram:** explains identities, ownership or operation order.
  Its topology and labels must be internally consistent, but it does not
  present a qualified kernel output.
* **Analytic educational example:** illustrates a stated mathematical map,
  such as the rational quarter circle or a boundary-collapsed triangular map.
  Its equations establish the example; they do not qualify an unrelated
  production constructor.
* **Measured kernel result:** must name the source recipe, code revision,
  actual output and measurement method. Prefer rendering those stored data
  directly and retain their provenance.

The present guide deliberately labels its conceptual and analytic figures.
For certified body outputs and numerical measurements, follow the linked
evidence records and the existing gallery.

Maintenance rule
-----------------

Do not hand-edit a generated SVG. Change its inputs or renderer and regenerate.
Do not update a mathematical caption merely to fit a visually convenient
drawing. If a capability changes scope, update the page, its evidence links
and the figure description together.

These figures explain the proof strategy. The obligations themselves remain
those of :doc:`proof-contract` and the active capability specifications.

Inspect the rendered manual
----------------------------

After building, run the optional offline browser check with Playwright
and Chromium installed. Use the Playwright browser by default or pass
a local executable as shown below.

.. code-block:: sh

   python3 scripts/manual_atlas/browser.py --browser /usr/bin/google-chrome

This checks image loading, document overflow, rendered math errors and
the enlargement controls at three viewport widths. Review the screenshots
and the drawings themselves for meaning, occlusion and legibility.
