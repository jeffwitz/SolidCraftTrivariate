SolidCraft Trivariate
=====================

SolidCraft Trivariate is a native volumetric CAD research kernel, built for
isogeometric analysis. Its Rust implementation constructs and edits material
as persistent rational NURBS volumes. The STEP boundary is a derived view;
feature history and exact volume maps remain authoritative. Geometry and
analysis are qualified separately, on explicitly admitted families.

Choose a route
--------------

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
