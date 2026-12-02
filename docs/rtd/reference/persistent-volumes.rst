Persistent NURBS volumes
========================

A volume is an editable geometric object, not one cell of a certificate.
That distinction is central to the construction strategy described in
:doc:`kernel-philosophy`. A single NURBS parent can contain several knot
spans, retain its identity through refinement, and supply temporary Bézier
cells to algorithms that need them. Introducing a knot does not, by itself,
create a new solid or a new interface between parents.

.. figure:: ../_static/kernel-figures/persistent-parent.svg
   :target: ../_static/kernel-figures/persistent-parent.svg
   :alt: One persistent parent contains additional knot spans after refinement; a separate temporary view exposes its Bézier cells.
   :figclass: kernel-figure

   Representation refinement and certificate extraction are different from
   persistent partitioning. The schematic explains ownership; it is not a
   geometric validity certificate.

Four objects with different responsibilities
--------------------------------------------

.. list-table:: What persists, and why
   :class: kernel-contract-table
   :header-rows: 1
   :widths: 23 43 34

   * - Object
     - Responsibility
     - Effect of knot insertion
   * - Design face or edge
     - Carries selection and feature lineage across parent regions.
     - Shape-preserving refinement retains its lineage.
   * - NURBS parent
     - Owns degrees, knot vectors and homogeneous controls.
     - Its representation changes; its map and ID remain identical.
   * - Nonzero knot span
     - Delimits a polynomial/rational piece of that map.
     - The span partition becomes finer.
   * - Extracted Bézier cell
     - Supplies a derived control net for a local calculation or proof.
     - It is regenerated; it is not a new persistent parent.

The distinction prevents a storage choice from dictating the topology of
the material. With one Bézier block per persistent entity, a new span could
be represented only by making children. Matching whole child faces then
encouraged cuts to propagate through the neighboring complex. A native
parent instead records those spans in its own knot vectors. Its neighbor
can retain a different representation of the same interface, as explained
in :doc:`exact-interfaces`.

What the native representation stores
-------------------------------------

``NurbsVolume`` stores an ``id``, three degrees, three rational knot vectors,
the tensor control-net shape, and homogeneous controls
:math:`(wx,wy,wz,w)`. The represented map is

.. math::

   X(u,v,w)=
   \frac{\sum_{ijk} N_i(u)M_j(v)L_k(w)\,\omega_{ijk}P_{ijk}}
        {\sum_{ijk} N_i(u)M_j(v)L_k(w)\,\omega_{ijk}}.

Here the third parameter :math:`w` is distinct from the stored homogeneous
weight, written :math:`\omega`. Positive weights give a nonzero denominator;
they do not establish that the map is one-to-one. Structural validation
checks dimensions, knots and weights. Physical validity is a separate
obligation in :doc:`proof-contract`.

A Bézier block is the single-span case. ``from_bezier`` therefore preserves
its ID while making the knot vectors explicit. ``BezierCellView`` retains
the source parent ID and its interval in the original parent coordinates.
The extracted cell itself uses local coordinates: a derivative or integral
must account for that interval change.

Exact edits and geometric edits
-------------------------------

Knot insertion, degree elevation and extraction preserve the map exactly.
Knot removal is accepted only when exact reinsertion reconstructs the
homogeneous coefficients. A visually straight control polygon is not enough
to establish this identity. These operations are representation changes;
moving controls for a fillet is a geometric change and needs a new geometric
certificate.

The implementation calculates with arbitrary-precision rationals before
encoding the persistent data. Storage is bounded, so an exact mathematical
result may still produce an arithmetic/storage refusal. See
:doc:`exact-arithmetic` for the difference between exact predicates, bounded
serialization and numerical external checks.

This remains a tensor-product representation. Inserting a knot introduces
a parameter plane across the parent. It does not provide arbitrary local
T-spline or hierarchical refinement. It does, however, avoid forcing that
plane into a neighbor whose physical trace has not changed.

When a new parent is justified
------------------------------

The policy does not prohibit partitioning material. A topology change, a
new geometric support, or preparation of an admitted corner neighborhood
may justify new parents. The reason and source lineage must be explicit.
A new representational span stays in the knot vectors of its parent.

For :doc:`embedded-edges`, preparation builds the folded supports first.
Subsequent admitted fillet/chamfer edits preserve that prepared set of parent
IDs. This is stronger than preserving only the total number of blocks, and
more specific than promising one chart for an arbitrary solid. Unaffected
parents and their protected interface maps remain exact invariants. A design
edge can sit at a knot line on a boundary region of one parent. A design face
can combine regions from several parents under a common lineage. Extracted
cell faces may also be internal to one parent. Use the design identity and
region lineage to carry selection across edits and the native interface
records to reason about continuity and coverage.

Evidence and implementation
---------------------------

The authoritative rules are the
`persistent-parent decision <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/decisions/2026-12-01-native-nurbs-parents.md>`_
and the
`native-volume capability <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/native-nurbs-volumes.md>`_.
The storage schema is specified by the
`native-body format decision <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/decisions/2026-12-01-native-nurbs-body-format.md>`_.

The implementation is in
`nurbs_volume.rs <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/nurbs_volume.rs>`_
and
`nurbs_body <https://github.com/jeffwitz/SolidCraftTrivariate/tree/main/src/nurbs_body>`_.
The
`volume tests <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/tests/nurbs_volume.rs>`_
exercise exact evaluation, representation changes and refusals; the
`temporary-view tests <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/tests/native_nurbs_body_views.rs>`_
check that derived views do not replace the canonical parents. These are
evidence for the stated operations, not a proof of universal geometric or
analysis admissibility.
