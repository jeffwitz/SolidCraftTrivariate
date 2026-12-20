SolidCraft Trivariate
=====================

.. image:: _static/atlas/bracket.png
   :alt: Sampled NURBS surfaces of the FieldCraft bracket. Both bores and the inner fillet are orange.
   :class: manual-hero
   :target: reference/analysis.html

From an editable NURBS solid to an elastic solution. Explore the construction
history, inspect the geometry proofs and see how the choice of displacement
field affects the result.

Choose a route
--------------

* **From a sketch to a certified sweep.** :doc:`reference/certified-sweeps`
  connects coverage, regularity and a compatible mechanical space using
  the article's figures. :doc:`how-to/prepare-sweep` runs the example.
* **Intersecting cuts.** :doc:`reference/atlas-protocol`
  follows the sketch, fork transition, immersed THB and checks against FEM.
* **Understand the mathematics.** :doc:`reference/cad-to-iga` traces the
  geometric contract, singular maps, continuity and integration from the weak form.
* **Identify the method.** :doc:`reference/field-contract` compares fitted IGA,
  immersed splines and FEM on the same two cuts, before and after refinement.
* **Start on the desktop.** :doc:`tutorials/pocket-study` follows a plate from
  the first sketch to a section through the computed stress field.
* **Check a solution.** :doc:`tutorials/shaft` compares three IGA spaces
  and tetrahedral FEM against an exact three-dimensional stress field.
* **Learn by doing.** :doc:`tutorials/compact-pocket` takes you from
  a native construction history to a checked elastic solution.
* **Complete a task.** :doc:`how-to/index` covers running a job,
  diagnosing a refusal and opening results in FieldCraft.
* **Look up a contract.** :doc:`reference/current-capabilities` lists
  admitted classes. :doc:`reference/singular-maps` specifies the
  determinant tests, displacement constraints and automatic quadrature.
* **Understand a decision.** :doc:`explanation/singular-maps` explains
  why a smooth solid can require special integration. For design intent
  start with :doc:`reference/kernel-philosophy`.

Browse the :doc:`illustrated chapter directory <reference/index>`.
For the illustrated CAD sequence see :doc:`reference/native-feature-history`.
Older workstation and benchmark examples retain their original scope.

.. toctree::
   :maxdepth: 2

   tutorials/index
   how-to/index
   reference/index
   explanation/index

Explore the `interactive geometry gallery <https://jeffwitz.github.io/SolidCraftTrivariate/>`_
to compare Bézier cells and NURBS covers of the same parts. For an application
that calls the crate directly, open the `Rust API <api/solidcraft_trivariate/index.html>`_.
The figures in the construction guide have a
:doc:`reproducible source workflow <reference/illustration-workflow>`.

The `published Sphinx / RTD manual <https://jeffwitz.github.io/SolidCraftTrivariate/manual/>`_ is also linked from the
project overview. For an offline combined gallery and full manual build,
see the packaging instructions in the
`site README <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/site/README.md>`_.
