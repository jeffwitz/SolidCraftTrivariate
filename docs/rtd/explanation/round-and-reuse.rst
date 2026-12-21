Why a smaller round need not change the mesh
=============================================

Suppose a designer changes only the outside radius. The useful question
is not “how far did the controls move?” but **“can each cell still play
the same role, with the same oriented neighbours?”** Two meshes with the
same counts can answer no. Two meshes with different coordinates can
answer yes. The :doc:`shape tests <regular-maps>` have to pass again
on the new cells, even when every neighbour stays the same.

The extra length goes somewhere
--------------------------------

Take a normal section at a right-angled corner. Measure inward from the
wall and downward from the top. A circle tangent to both planes has its
centre at **(R, R)**. Moving just one coordinate would lose a tangency.
The three quads also share an interior vertex, at **(3R/5, 3R/5)**. Both
points travel along the bisector. The second is *not* the circle centre.

.. figure:: ../reference/images/round-transport.png
   :class: plate
   :alt: Across the round the two centres move on the diagonal. Along it the first interval grows from 3.51 to 5.00 mm with fixed inner cuts, but only to 3.74 mm after redistribution.

   **Two views of one edit, R2 to R0.51.** Left: the drawing points up,
   so downward distances have negative vertical coordinates. Circles mark
   centres, squares mark the inner junctions. Right: the
   dark first interval is one of twelve on the short rim. Grey is the
   original. Red fixes all interior cuts and concentrates the extra length
   at the ends. Green distributes it. The red row explains a failed idea;
   it is not an allowed result.

A uniform rescaling changes all three singular values of a map derivative
by the same factor. Their ratio, the spectral condition number, stays
unchanged. This edit is **not** a uniform rescaling: the round gets
narrower across the edge while the distance between the two miters grows
along it. Leaving the neighbouring cuts fixed stretches just the two end
cells. A good normal section alone cannot certify a three-dimensional map.

Two lengths instead of one
---------------------------

**R** is the requested physical radius. It sets actual contacts, clearance,
material, the boundary sent to CAD and the area that can carry pressure.
**A** is the interior layout size. It fixes the pattern of subdivisions,
webs and turn regions. Initially A normally equals R. An initial layout
can also be specified independently. On reopening, recover it from the
span vertices of **all four lower miters** and check by full replay. It
is not a hidden radius in the last solver run.

For this particular right-angle construction:

#. Rebuild the meridian, not just the arc. Move the adjacent trace inward
   by R − A. Move its three levels down by zero, half that difference and
   the full difference. Keep the far trace of the next cell fixed.
#. When R is smaller than A, keep each station's **fraction** of the old
   contact interval. An interval from a to b now runs from a + (R − A) to
   b − (R − A). Apply the same fractions to the neighbouring traces. Also
   move the seam between the two arc sectors. Splitting an exact arc at a
   different parameter does not change the circle. For growth, move the
   endpoints and incident traces without crossing a fixed station.
#. Check clearance including **twice the thin wall thickness strictly
   below both R and A**. Recertify the complete material, approximation
   bounds and closed-span quality. Moving guides only proposes a candidate.
   These examples are not a guarantee for every smaller radius.

What stays the same?
--------------------

The owner rule `U0-E <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/decisions/2026-12-21-deform-before-repartition.md>`_
requires deformation before repartition for dimensional edits. It does
not say that adding a new hole should preserve topology. Nor must the
implementation be incremental: full replay can preserve connectivity.

* **Logical contacts.** Pair the parents, contact sides, orientations and
  design owners. This can survive the loss of a repeated layer.
* **Fine partition.** Pair the individual cell types, roles, oriented
  joins and boundary labels. In the :doc:`radius exercise
  <../tutorials/crossing>`, 6,574 cells and 18,354 oriented joins
  correspond one for one. The counts alone would not prove this.
* **Geometry.** Compare complete rational nets only after establishing
  correspondence. Moving a wall can change a net without changing any
  neighbour. Proof boxes and quadrature subcells are not new CAD cells.

A bad candidate, an exhausted budget or an inconclusive proof does not
establish that a new topology is necessary. A capability allowing a
change must justify the obstruction, record affected incidence and
lineage, and revalidate the result. The protected radius-only editor has
**no repartition branch**. It preserves or refuses, leaving the previous
revision byte-identical. Do not infer this protection for depth or height.

Why a fixed map can still need new integration
-----------------------------------------------

Think of one hex next to the moving band. Its own controls are unchanged,
but the gradient used by the :doc:`affine correction <fitted-thb>` depends
on edge directions at a shared vertex. If an adjacent edge moves, even
that hex can need different shape gradients. A geometry digest alone is
not a safe key for the local stiffness contribution.

.. list-table:: Independent checks before sharing work in the fitted profile
   :header-rows: 1
   :widths: 28 40 32

   * - Candidate
     - What has to agree
     - What can still change
   * - Sparse block pattern and scatter plan
     - Ordered discrete supports and numbering, not just parent adjacency
     - Every coefficient
   * - Integrated gradient products
     - Map, subspan, quadrature, extraction, correction and neighbouring stencil
     - Linear isotropic material
   * - Unit load integrals
     - Loaded face, integration inputs and trace basis
     - Traction vector
   * - Assembled stiffness
     - Actual space, supports, integration, geometry and material inputs
     - Right-hand side at fixed space

In the `protected engineering checks <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/STATUS.md>`_,
R2 → R2.1 and R2 → R0.51 were **separate** edits from the same start.
Both retained all 18,354 oriented joins. Of 6,574 nets, 580 changed.
Of the remaining 5,994, another 128 had changed dependencies. That left
**5,866** reusable volume products at **L0, Gauss 4**. The cold assembly
was the check on the entire matrix and load, not just the count.

These are not timings. The optional :doc:`assembly cache
<../how-to/choose-route>` does not save a numerical factorization or a
solution. Changing stiffness requires new numerical work. A different
load can change refinement decisions. Recompute the indicators; do not
project the L0 counts onto L3 or confuse the map bound with the condition
number of the constrained stiffness matrix.

Next, hold the design fixed and :doc:`refine the displacement field
<fitted-thb>`.

:doc:`Try the edit <../tutorials/crossing>` ·
`Detailed radius construction <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/protected-rim-layout.md>`_ ·
`Assembly checks <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/shared-thb-assembly.md>`_
