Where immersion and B-reps fit
===============================

A boundary representation (B-rep) can tell us where material ends without
telling us how to sweep a regular coordinate system through the interior.
For a part beyond the current constructors, this distinction is useful:
a spline field can be defined in physical space. It does **not** solve
the separate problem of measuring the material or identifying the loaded
surface.

.. figure:: ../_static/atlas/field-and-atlas.svg
   :class: atlas
   :alt: A fitted partition at left, and Cartesian cells crossing the boundary of the same notch at right.

   Imagine a cell crossing the notch. On the right the spline exists on
   both sides of the boundary. Only its part inside the solid contributes
   to stiffness. Cutting at the cell centre would change the material.

Three ways to answer “where do we integrate?”
----------------------------------------------

**Shared fitted volume.** Both the map used for integration and the
coordinates of displacement functions come from the saved geometry.
The displacement degree need not match the map degree. The standard
examples are the :doc:`compiled sweep <../tutorials/first-volume>` and
:doc:`crossed opening <fitted-thb>`. No background grid is required.

**Immersed field on native geometry.** Keep the audited trivariate maps
for material, surface normals and quadrature. Map a quadrature point to a
physical position, then evaluate the Cartesian splines active there. The
field can pass smoothly across an artificial chart seam. This is what
``physical_q2_c1`` means. A *fitted integration atlas* can therefore carry
an *immersed displacement field*. The :doc:`direct atlas experiment
<../reference/atlas-protocol>` is an example, not the shared C5 worker.

**Immersed field on a boundary model.** Without usable volume maps, a
separate integration procedure is needed. In the `C5 B-rep control
<https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/recipe-turn-thb.md#mechanical-comparison>`_
SolidCore rebuilt a B-rep from the sketches. Surface flux on a direct
1 µm triangulation supplied moments for integration. It did not classify
each background cell as entirely full or empty. The domain, quadrature
and trace discretization differ from those of the native study. This
was a named comparison, not acceptance of arbitrary imported STEP files.

If all you have is a skin
--------------------------

Keep the original B-rep. First look for a matching native document and
revision. Without them, do not manufacture a parent lattice, design names
or a saved load from the tessellation. A future general surface adapter
would have to establish at least closure, orientation, material classification,
cut-region integration, support stability and boundary selections. A
watertight picture alone cannot establish those properties.

The current :doc:`native immersion commands <../how-to/refine-physical>`
need a supported **native** input. They are useful for existing eligible
parts without a shared fitted profile and for comparing methods. They do
not import a free-standing B-rep. A failed shared certificate must be
reported, never hidden by switching to a background grid. Keep the
:doc:`earlier fitted failures and immersed comparisons
<../reference/field-contract>` as controls. Use the :doc:`route guide
<../how-to/choose-route>` to decide what you can actually run.
