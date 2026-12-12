Exact interfaces without matching knot vectors
==============================================

Two parents may share exactly the same face while storing different degrees,
knot vectors or homogeneous control nets. Requiring identical storage on
both sides confuses a representation with the geometric map it represents.
The native interface mechanism instead states a correspondence between two
parent-side regions and proves equality under that correspondence.

.. figure:: ../_static/kernel-figures/exact-interface.svg
   :target: ../_static/kernel-figures/exact-interface.svg
   :alt: Two differently partitioned parent faces are compared through an oriented temporary common grid without changing either parent.
   :figclass: kernel-figure

   The comparison grid belongs to the proof, not to the stored model.
   Matching drawn points are illustrative; the implementation checks exact
   polynomial identities over each common region.

The interface is an explicit statement
--------------------------------------

A ``BoundaryRegion`` identifies a parent, a lower or upper coordinate side,
and a rectangular interval in its two tangential parameters. A
``VolumeInterface`` pairs two such regions and supplies their orientation.
The admitted correspondence includes tangential-axis exchange, reversals,
and affine changes of interval. It therefore handles partial parent sides
and all eight square orientations without requiring equal knot partitions.

For face maps :math:`F_A` and :math:`F_B`, the claim is

.. math::

   F_A(s,t)=F_B\bigl(\rho(s,t)\bigr)

throughout the paired region. The stored correspondence :math:`\rho` is
part of the claim. Two surfaces covering the same physical set, but with an
unknown nonlinear change of parameter, are not automatically an admitted
interface. Nonrectangular trimmed regions and general nonlinear
reparameterizations need different machinery.

How the equality is proved
--------------------------

The comparison first expresses both regions in common oriented coordinates.
It combines their breakpoints and degree requirements, then creates exact
restrictions and degree-elevated Bézier views on each common cell. All of
this is temporary. Neither parent receives the other parent's knots, and
neither parent changes identity.

Writing a rational trace as :math:`N/D`, the coordinate-wise identity is

.. math::

   N_A D_B-N_B D_A=0.

The implementation compares the Bernstein coefficients of these polynomial
cross products exactly. Positive weight coefficients establish nonzero
denominators on the compared cells. This also accommodates different
homogeneous gauges: equality does not require byte-identical control nets.
Sampling a finite collection of points would not prove the same result.

The returned ``InterfaceCertificate`` records the comparison degrees,
common knots, cell count and proof method. An exceeded comparison budget is
a refusal to complete the proof, not permission to accept a numerical fit.
The common grid can be larger than either input partition; its cost is
visible without turning it into persistent topology.

What can remain local
---------------------

Suppose parent A receives a new knot and parent B stays byte-identical.
Exact insertion leaves A's map unchanged, so the existing face equality can
still be established. This is the basic reason that representation
refinement need not propagate through the whole body.

Now suppose a geometric edit moves A's shared face. In that case the proof
has a different subject: B must present the same new trace, or the operation
must be refused. A shared physical boundary cannot be left behind merely
because A has native knot vectors. The distinction explains both the
locality of :doc:`embedded-edges` and the endpoint difficulty in
:doc:`pocket-terminations`.

Unchanged geometric sets also need care. Moving a face's parameterization
while preserving its image may break the stored affine correspondence.
The operator must preserve that correspondence, provide an admitted updated
one, or reject the edit. Parameter identity is a useful exact contract; it
is more specific than coincidence of two unparameterized surfaces.

.. figure:: ../_static/atlas/coupling.svg
   :class: atlas
   :alt: A short interface ends on a longer side. An auxiliary cut aligns the two trace grids.

   Section through a T-junction. The temporary partition serves the conforming Q2 profile. Orange dots are scalar field locations along the interface, not geometry controls.

What this certificate does not establish
----------------------------------------

An interface identity proves that two trace maps meet as stated. It does
not prove that their parent interiors lie on opposite sides, that either
map is injective, or that the union covers precisely the requested material.
A duplicate overlapping parent can have perfectly equal traces. Material
coverage, nonoverlap and boundary orientation therefore remain distinct
construction obligations in :doc:`proof-contract`.

Nor does geometric trace equality define a globally smooth analysis space.
Matching displacement values, derivatives, degrees of freedom or weak
coupling operators are analysis decisions. A CAD interface certificate is
necessary evidence for some of those constructions, not their replacement.

Evidence and implementation
---------------------------

The executable mechanism is
`nurbs_interface.rs <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/nurbs_interface.rs>`_,
using the exact projective tensor comparison in
`exact/projective.rs <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/src/exact/projective.rs>`_.
The
`parent-interface tests <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/tests/nurbs_parent_interfaces.rs>`_
cover partial regions, all eight orientations, unequal representations,
genuine mismatches and refinement of only one parent. The
`native-volume capability <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/native-nurbs-volumes.md>`_
defines the admitted correspondence and the unchanged-neighbor requirement.
Together they make the locality claim inspectable without assuming that
all geometrically coincident surfaces have been solved.
