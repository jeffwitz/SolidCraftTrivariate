How-to guides
=============

* :doc:`Start from your files <choose-route>`: distinguish a sketch, a
  native revision, an old study and a surface model.
* :ref:`Compile a sweep <shared-native-sweep>`, add a lip or run the
  :doc:`automatic study <prepare-sweep>` on an existing history.
* :ref:`Install the matched desktop <linked-fitted-thb>`, submit an edit and
  :doc:`reopen the active study <solidcraft-fieldcraft>`.
* :doc:`Read a result <check-field-contract>` or :doc:`compare engines
  <compare-native-elasticity>`. If a radius edit fails, start with the
  :ref:`checks on the extracted maps <regular-span-certificate>`.

.. toctree::
   :maxdepth: 1
   :hidden:

   choose-route
   prepare-sweep
   solidcraft-fieldcraft
   check-field-contract
   compare-native-elasticity

.. toctree::
   :maxdepth: 1
   :caption: Other profiles · not repairs for a refused shared edit

   refine-physical
   Polynomial Rust solver diagnostics <diagnose-singular>

Find a recipe your executable supports
--------------------------------------

Run ``solidcraft-trivariate capabilities`` and look up the recipe's
``family`` in :doc:`../reference/catalog`. Each example is taken from the
same source revision as the executable used to build this manual.

.. _bracket-from-history:

Build a bracket from its feature history
----------------------------------------

.. code-block:: sh

   cargo fetch --locked
   mkdir -p build
   cargo build --release --locked --offline
   cli=target/release/solidcraft-trivariate
   "$cli" import-solidcraft-sketch tests/references/solidcraft_sketch_bracket.timeline.json build/bracket.model.json
   "$cli" audit build/bracket.model.json
   "$cli" export-step build/bracket.model.json build/bracket.step

This importer retains the sketch, extrusion and bore intent. On the admitted
equal-leg history the compact construction gives ten cells. The historical
``import-solidcraft`` adapter consumes a different input format.
See :doc:`../reference/construction` for fallback conditions.

Run a bonded solid with automatic joins
---------------------------------------

Use the ordinary ``solve-job`` command with the raw model and a
``spline_feature_load_v1`` job. :doc:`../reference/automatic-continuity`
includes a runnable tension case, the expected reaction and the field rules.

Test a continuity change on an existing part
--------------------------------------------

.. code-block:: sh

   cli=target/release/solidcraft-trivariate
   src=docs/results/s3-face-pocket.model.json
   "$cli" recover-pair-parents "$src" build/s3-pairs.json
   "$cli" export-inherited-space "$src" tests/references/matched_chart_jets.plan.json build/s3-field.json
   "$cli" audit-inherited-space build/s3-field.json
   "$cli" solve-job build/s3-field.json tests/references/s3_inherited_stress.job.json build/s3-solution.json

Compare the recovered pair count with the number of smooth field interfaces.
Then inspect ``energy_n_mm``, ``relative_residual`` and the force and reaction
vectors in the saved solution. To compare fields under a spatially varying
load, run ``make check-inherited-corpus``. Its manufactured solutions measure
error against the same physical displacement on each candidate space.

Rebuild the manual and API
--------------------------

.. code-block:: sh

   python3 -m venv .venv
   .venv/bin/pip install -r docs/rtd/requirements.txt
   make docs SPHINXBUILD=.venv/bin/sphinx-build
   python3 -m http.server --bind 127.0.0.1 --directory build/manual 8000

Open ``http://127.0.0.1:8000/`` for the manual only. The project and
gallery links need the complete site. The build generates the command and recipe
catalogue from the Rust executable, includes the crate's rustdoc and
checks the construction guide's SVG figures. After that first build,
a prose or illustration change can use the shorter loop:

.. code-block:: sh

   make docs-figures
   make docs-html SPHINXBUILD=.venv/bin/sphinx-build

``docs-html`` checks figure freshness and local navigation without rebuilding
the CLI or Rust API. Re-run ``make docs`` when those inputs change. See
:doc:`../reference/illustration-workflow` for editable parameters, figure
registration and visual review. Documentation changes do not require a full
geometry qualification campaign.

To preview the complete site from a **clean committed checkout**, stop the
server, then run:

.. code-block:: sh

   make docs-preview SPHINXBUILD=.venv/bin/sphinx-build
   python3 build/public-html/SolidCraftTrivariate-Site/LANCER-LE-SITE.py

The second command starts a local server with the complete project
navigation. The launcher also works from an extracted site archive. It
is not an executable at the root of the source checkout.

Read the Docs uses the repository's ``.readthedocs.yaml`` to prepare the same inputs.
For a hosted Read the Docs project, import the public GitHub repository
``jeffwitz/SolidCraftTrivariate``, select ``main`` and use the configuration
in the repository root. The import requires access to a Read the Docs
account. The public GitHub Pages workflow also packages the site, checks
navigation and audits the offline archive before publication.
`Read the Docs project import <https://docs.readthedocs.com/platform/stable/intro/add-project.html>`_.
