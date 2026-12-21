From an exact sketch to a mechanical space
===========================================

**A blind pocket has two different kinds of wall.** Above the floor the
wall is a free surface. Continue it downward on paper: the same curve is
now a useful construction line *inside* the solid. A solver must transmit
displacements across that line. It must not apply pressure there. A
triangulated preview cannot make that distinction for us. The design
operation, its depth and the identity of the stock can.

This chapter follows the three test cases in the
:download:`research article <../../../article/article.pdf>` (Figs. 11–12).
For the execution steps, see :doc:`../how-to/prepare-sweep`. For the harder
case of two intersecting cuts, follow the :doc:`illustrated construction
<../explanation/construction>` and :doc:`shared-volume`. Its round and bevel are not silently removed
to fit this simpler class.

.. figure:: ../../../article/Figure/11-sweeps.png
   :class: atlas
   :alt: Actual section maps for shaft, annulus and closed bottom. Green axial joins share slopes; orange joins at the floor share values only.

   The sections above come from rational controls; the axial cuts below are
   schematic. In C the yellow material exists only behind the recess. The
   axial joins stop at the free floor. The counts refer to disposable
   analysis cells and faces, not to permanent CAD entities.

1. What does “exact” buy us?
-----------------------------

Start with the complete stored design. For a native study the kernel first
replays the history and checks the **stored volume**, not a rendered skin.
A raw sketch is a separate input, not a way to prove equality to an edited
body. An extrusion of height :math:`H` with a top removal starting at
:math:`f` has material sections

.. math::

   \Omega_z = \begin{cases}
     S, & 0 < z < f, \\
     S \setminus D, & f < z < H .
   \end{cases}

Here :math:`S` is the stock and :math:`D` the opening. The solid includes
the appropriate boundary limits. Setting :math:`f=0` gives a through cut;
without a cut simply use :math:`S` throughout. The construction must put
an interface **at** :math:`f`, not at a nearby convenient layer. Only the
land :math:`S\setminus D` belongs to the loaded top in case C.

A rational sketch segment is a polynomial in homogeneous coordinates
:math:`(X,Y,W)`, read as :math:`(X/W,Y/W)`. Exact restriction and degree
elevation preserve its locus. A monotone fractional change of parameter
can redistribute stations without fitting a new curve. Each resulting
wall keeps its operation, entity and oriented interval in the **original**
knots. Two neighbouring maps must agree over the entire oriented face,
not just its corners. Here the homogeneous nets themselves match, which
also makes it possible to share rational displacement coefficients.

“Exact” is relative to the **quantized design input**. It is not a bound
on an unknown ideal shape before import. A general offset or rolling
blend may require a separate certified approximation over a stated
domain. An attractive plot or a small point sample is no such certificate.
See :doc:`exact-arithmetic` and :doc:`exact-interfaces`.

One solid does not require one basis
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The opt-in native sweep compiler plans the final cross-section **before**
choosing its NURBS parents. Each section chart owns one parent, not one
parent per integration cell. The recipe is the design definition. The
compiled parents are the geometric authority for that revision. Replaying
the definition when reading a file checks the whole body against its
stored coefficients, topology and lineage. It is not a second partition
for mechanics. Older constructors and the separate research trials have
not all migrated to this contract.

Consider a 17 mm extrusion with a blind cut ending 1 mm above the base.
No division into 4 through 16 equal layers places that floor exactly. In
this case the compiler takes one span below and three above, of heights
1 mm and 16/3 mm respectively. There are 16 annular parents of full height
and 12 short parents in the example in :doc:`../how-to/prepare-sweep`.
Their total of 16 × 4 + 12 × 1 = **76 spans** is a way of reading 28
parents. A partial interface joins each short perimeter wall to the lower
part of a tall wall. The remaining upper part is exposed. Only the latter
carries the cut's physical wall identity.

.. figure:: images/shared-volume.png
   :class: atlas
   :alt: Cross-section with 12 short parents inside 16 full-height parents; axial cut and computed vertical displacement on the upper land.

   The gold plug closes the recess. The middle view omits partitions inside
   that plug. Dashed axial joins share slopes; the orange join shares only
   displacement. On the right, the white opening has no loaded top face.
   The plotted samples illustrate the solution, not a local error bound.

Each quadratic axial parent stores double interior knots at the exact
normalized stations. Re-extraction must recover the certified homogeneous
coefficients, up to a single positive scale per span. This transfers the
map bounds on **local unit cubes**; it does not assert the same condition
bound for a whole parent in a different parameter scale. The solver uses
the actual span height for gradients and integration. It may choose cubic
displacements and share slopes inside each uniform run, without changing
those quadratic geometry coefficients. At the floor the field shares
values only. A job that cannot afford the extracted spans cannot request a
different solid by lowering its budget.

2. Why three checks rather than one Jacobian test?
--------------------------------------------------

**Material coverage.** For a solid, certify a simple single turn around
an interior point. For one removal, construct matching sectors between
the opening and the convex stock. Below a blind floor add the missing
disk. A collar meets an inset polygon whose paired half-sides form finite
quadrilaterals in the core. Even the shaft axis has full cells; no face
has collapsed to a line. Each product layer then sweeps exactly the
required section.

Why does this disk cover the section *once*? The outer loop has winding
number one inside and zero outside. Regular oriented charts contribute
positive local degree. At an interior edge the two charts lie on opposite
sides. At a vertex the oriented wedges turn a positive integral number of
times, so the interior map is open there too. Two preimages on an edge or
vertex would imply nearby interior overlap, contradicting the boundary
degree. This argument needs the disk topology, oriented traces and simple
boundary; **it does not follow from a positive determinant alone**. See the
`disk proof <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/analysis-pocket.md>`_.

**Regularity.** For the selected analysis maps, rational bounds prove on
each *closed* unit cube

.. math::

   W>0, \qquad \det J>0, \qquad \kappa_2(J)\leq 50, \qquad J=DX.

This rules out both an inversion and an arbitrarily compressed coordinate
relative to the other two. It does not bound the condition number of the
assembled stiffness matrix. Failure to obtain this certificate declines
this particular analysis map. Some perfectly valid CAD maps have boundary
singularities; see :doc:`singular-maps`.

**Analysis admissibility.** We still have to exhibit a conforming space,
the correct essential conditions, well-defined integrals and a numerical
solve that passes its checks. An equilibrium residual can be tiny even
when a trial space contains too few modes near a notch.

3. Which faces are smooth, and why?
------------------------------------

The automatic straight sweep uses a rational section elevated to common
bi-degree at least four on solids and five with a cut. Reusing the positive
weights includes physical affine coordinates in the span. Multiply this
section space by cubic Bernstein polynomials along the affine extrusion.
There is no smoothing of the computed stresses.

* On a **vertical face**, orient the matching section edge and identify
  field coefficients. This gives one displacement trace, hence C⁰. Neither
  neighbours' different transverse clocks nor their normal slopes have
  been assumed identical.
* At a **join in the same column**, the section map is unchanged. For
  successive lengths :math:`h,k`, let :math:`c,d` be the final two cubic
  ordinates and :math:`a',b'` the next two. Use

  .. math::

     d=a'=\frac{k c+h b'}{h+k},\qquad
     \frac{3(d-c)}{h}=\frac{3(b'-d)}{k}.

  These are physical slopes. In the automatic uniform stack :math:`h=k`,
  so the shared endpoint is simply the midpoint of two independent
  ordinates. Four cubic intervals then take ten scalar coefficients rather
  than thirteen for an uninterrupted C⁰ line, before supports.
* At the **floor station**, even the continuing ring shares only values.
  The boundary and neighbouring sections change there. A free surface has
  no second trace. Derivative constraints must not cross the re-entrant
  lip by extrapolating a missing neighbour.

The test is independent of load. Once tangential derivatives agree, the
remaining question is whether every assembled basis function has equal
physical normal derivative. With one common normal :math:`n`, require
:math:`n^T[J^{-T}\nabla_\xi\widehat N_i]=0` on the entire selected face.
Then all discrete fields have the same gradient on both sides. For a
single homogeneous linear elastic material this also gives equal traces of
:math:`\varepsilon`, :math:`\sigma` and :math:`\tfrac12\sigma:\varepsilon`.
Equal energy alone would not prove equal strain. And **two equal stresses
can both be wrong**.

4. What the tests establish
----------------------------

.. figure:: ../../../article/Figure/12-kirsch.png
   :class: atlas
   :alt: One slice of the Kirsch plate and two distinct one-sided stresses around 300 MPa at the top of each bore.

   The circles in the left panel are direct stress samples. The ring marks
   an extra boundary station. Each pair on the right is read at the same
   physical position without averaging across the vertical C⁰ join.

.. list-table:: Independent tests of six designs, each solved at orders 8 and 12
   :header-rows: 1
   :widths: 23 37 40

   * - Question
     - Exact reference
     - Interpretation
   * - Can the basis reproduce a known curved-solid solution?
     - Torsion of shafts of radii 5 and 7 mm. The exact displacement is
       :math:`\alpha z(-y,x,0)` relative to the axis.
     - Relative tensor differences below :math:`2.52\,10^{-12}`.
       This checks reproduction of products such as :math:`xz` on the
       collar, not convergence on a sharp edge.
   * - Can it approximate a non-polynomial stress concentration?
     - Kirsch, plane strain, exact boundary tractions on all four sides
       of the finite square. Remote tension 100 MPa. At :math:`(0,R)`,
       :math:`\sigma_{xx}=300` MPa.
     - At order 12 the full tensor differences over 1,728 sites are
       0.12533% and 0.13249% for radii 4 and 3.5 mm. This is a sampled
       norm and a known station, not an error bound on the maximum.
   * - Did the load follow the correct design region?
     - Downward 1 MPa on a 24 mm square minus an ellipse with semi-axes
       :math:`a,b`. The reaction must be :math:`576-\pi ab` N.
     - 538.300888 and 513.168147 N. No local reference for stress at the
       blind lip follows from this force balance.

The two Kirsch fields use 8,797 free components instead of the **count**
of 11,437 for equivalent cubic C⁰ stacks. The latter were not solved in
this test. These are not timing or equal-cost comparisons to immersion.
The analytical tractions and plane-strain constraints belong to the test
drivers, not to a general-purpose load editor. See the
`frozen protocol <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/sweep-oracles-protocol.md>`_
and `full fields and scores <https://github.com/jeffwitz/SolidCraftTrivariate/tree/main/docs/results/sweep-oracles>`_.

5. Why not require C¹ on every face?
------------------------------------

.. figure:: ../../../article/Figure/construction.png
   :class: atlas
   :target: https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/article/Figure/01-solid.pdf
   :alt: The stock, source sketches, single-sweep controls and planar turn fans on the crossed example.

   Figures 1–4 of the article. The crossed example is a separate construction. The sketches no longer
   give one unchanged section along a single sweep. Its 6,574 curved hexes
   are not an automatic straight-sweep result.

On the two-cut part, simply imposing every first-trace equality on the
original corrected space leaves at most 2,116 independent scalar modes
before supports. On the mixed backing only three axial joins were selected.
The central pressure tensor difference to graded FEM fell from 6.563% for
quadratic C⁰ to 3.252% for cubic C¹. **Cubic C⁰ gave 3.014%** on the same
sites. Here the richer degree mattered; C¹ removed modes without proving
an accuracy advantage. Further enrichment improved a new outer panel but
failed earlier panels. Substituting prisms in the fillet also failed the
local test. Read the article's comparison table and :doc:`field-contract`
before attributing local accuracy to a small jump or a good reaction.

6. Stop a treatment at two complete faces
------------------------------------------

.. figure:: images/local-rim.png
   :class: atlas
   :alt: Quadrant cutaways and meridians of the same circular opening before treatment, with a bevel and with a round.

   The teal lines are the two **protected** interfaces of one terminal
   span. Neither is divided. The transition happens inside the highlighted
   region, not across the whole height, the surrounding parents or the floor.

The stock here is 24 × 24 × 8 mm with one through bore of diameter 8 mm.
On the opt-in native compiler the upper lip involves eight of the original
64 cells. There is no need to project a new cut through the neighbouring
faces. Use a common meridian pattern on all eight sectors. The existing
angular parameter of the circular wall sweeps the two contact rails.
Match the entire rational face of the existing cell underneath and the
entire neighbouring face on the outside. This is stronger than preserving
their point sets: a basis can use the same trace coefficients after degree
elevation. Across the four-layer wall the lower three intervals retain
their original parameter values. The neighbour's link record may be split
at an **existing** knot without inserting a single knot in that neighbour.

A bevel replaces one terminal cell by two; this round uses five, avoiding
a collapsed edge where the arc joins a tangent. Thus the complete bodies
have 56 + 8 × 2 = 72 and 56 + 8 × 5 = 96 cells.
These are two constructive choices, not a proof of minimum size. The
method requires a common exact circle, clearance and certified regular
maps. A failed local bound means **stop**, not “propagate the cut further”.

7. Which side of the arc is the triangle?
------------------------------------------

.. figure:: images/prism-meridian.png
   :class: atlas
   :alt: All-hex and mixed meridians. The orange triangle is material. Its apex is inside the solid, opposite the old sharp edge.

   The two blue transitions keep the teal joins intact. Sweep the orange
   region along the bore to make a curved prism. The middle column is a
   transient experiment, not an editable mixed native body.

Putting the third vertex at the **old sharp corner** fails for a round.
The arc and each of the two straight cutaway edges are tangent where they
meet. Two independent reference directions would map to the same tangent
line there. Instead put P at the **centre of the arc**. PA and PC are now
radii, normal to the arc at A and C. The quarter disk is retained material.
An exact rational cubic triangle maps its two legs affinely onto PA and PC,
with positive determinant even at P. For the bevel an affine triangle works.

This distinction matters in three dimensions. Around a circular bore the
angular derivative is orthogonal to both directions of the section, with
length equal to radius times angular speed. The constructor bounds that
length away from zero and checks both transition cells separately. Even
when the prism is regular a transition can still fail its certificate.
A triangle is not a guarantee for a twisted rail or an arbitrary offset.

On the example, the mixed option uses 56 unchanged cells, 16 new hexes and
8 prisms. The round needs fewer charts this way, but the native bevel
already takes just two hexes per sector. Count all the connecting cells,
not just the one carrying the new surface. Neither topology is a universal
choice. Both field checks use C⁰ displacement joins and the full volume;
force balance alone cannot certify stress accuracy at the lip.
