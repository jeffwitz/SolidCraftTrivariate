SolidCraft Trivariate
=====================

SolidCraft Trivariate is a native volumetric CAD research kernel, built for
isogeometric analysis. Its Rust implementation constructs and edits material
as persistent rational NURBS volumes. The STEP boundary is a derived view;
feature history and exact volume maps remain authoritative. Geometry and
analysis are qualified separately, on explicitly admitted families.

Start with :doc:`reference/current-capabilities` for the dated implementation
status, and :doc:`reference/native-feature-history` for an illustrated
construction tree and replay example.

**Start with** :doc:`reference/kernel-philosophy` **to understand the kernel.**
Its illustrated guide explains why construction begins with sketches and
features, what a persistent volume is, how a local edit preserves its
neighbors, and which proofs make a candidate acceptable. Each chapter links
the idea to its implementation, admitted class and evidence.

For the desktop workflow start with :doc:`tutorials/solidcraft-plugin`.
For an installed FieldCraft client see :doc:`how-to/solidcraft-fieldcraft`.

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
`site README <https://github.com/jeffwitz/SolidCraftTrivariate/blob/docs/native-cad-overview/docs/site/README.md>`_.
