SolidCraft Trivariate
=====================

SolidCraft Trivariate builds solids from sketch and feature recipes. Its Rust
kernel represents material with rational volume maps. You can inspect their
interfaces and export the boundary to STEP. The native editing route retains
NURBS parent volumes through knot refinement and admitted feature edits.
The analysis chapters qualify field spaces and elasticity solves for their
named geometry families; that qualification is separate from CAD validity.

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
