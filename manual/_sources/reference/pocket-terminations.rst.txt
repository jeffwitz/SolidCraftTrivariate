Pocket-floor terminations: a coupled construction
=================================================

This case concerns the end of a **vertical pocket edge**, not the
:doc:`protected outer round <../explanation/round-and-reuse>`.

The public native path has a tested rectangular blind-pocket fillet with
one simple polygonal cap, one planar floor lineage, one unique pair of
lower supports and one straight orthogonal concave edge. The twelve
composed pocket workflows remain exploratory. Follow the
`project status <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/STATUS.md>`_
for the latest reviewed revision and the chamfer outcome.

A vertical edge of a blind pocket ends at its floor. Rounding that edge
changes material above the floor and changes the lower cap of its supporting
parent. Another parent occupies the material below. The endpoint is
therefore a coupled volume-construction problem, even when the profile of
the fillet itself is already known exactly.

.. figure:: ../_static/kernel-figures/pocket-termination.svg
   :target: ../_static/kernel-figures/pocket-termination.svg
   :alt: An upper treated wall meets a floor above complementary lower wall, floor and residual parents whose union retains the lower material.
   :figclass: kernel-figure

   The proposed local W/F/R layout redistributes lower charts while keeping
   their physical union fixed. The schematic does not certify intermediate
   maps, coverage or an arbitrary three-face blend.

Why a successful extrusion does not solve the endpoint
------------------------------------------------------

For a full extrusion, the two axial caps can be exterior boundary faces.
For a blind pocket, the lower cap is partly an internal material interface.
After editing the upper parent, the exact condition remains

.. math::

   F^+_{\mathrm{new}}(s,t)
   =F^-_{\mathrm{new}}\bigl(\rho(s,t)\bigr).

Leaving the lower map unchanged generally violates that identity. Extending
the fillet below the actual floor makes the maps meet by changing the wrong
material. Neither solution satisfies the intended feature. Coordinated
preparation of axial layers solves the original sharp interface; it does
not by itself solve the treated one.

The useful invariant is that the **physical union of material below the
floor remains unchanged**. This permits lower parents to exchange material
through a coherently moved internal interface. Their individual control
nets and images need not remain fixed. On the floor, the visible footprint
also changes: material added above part of that plane turns that area from
an exterior floor face into an internal interface. Geometric and semantic
updates must agree.

A deliberately limited target
-----------------------------

The initial target is one straight, concave, orthogonal pocket edge with a
constant treatment from the true floor :math:`z_f` to :math:`z_t`. The fillet
meets the floor with a remaining sharp seam. It is not a smooth rolling-ball
blend of three incident faces, and its radius does not secretly taper near
the endpoint.

For a circular concave fillet of radius :math:`r`, the intended added
material is the swept section :math:`A_r\times[z_f,z_t]`, with

.. math::

   \Delta V=\left(1-\frac{\pi}{4}\right)r^2(z_t-z_f).

A chamfer with orthogonal setbacks :math:`s_1,s_2` has volume increment
:math:`s_1s_2(z_t-z_f)/2`. These formulas specify an independent physical
target. Merely producing that scalar volume would not prove that the right
material was added at the right location.

The W/F/R candidate
-------------------

The local candidate uses an upper wall parent and three complementary lower
parents: wall support W, floor support F and residual support R. The sharp
wall/floor rail is shared by W and F; their opposite rails stay fixed. R
fills the residual section. The treated upper rail is reused exactly by
the lower wall and floor supports, so the changed interface can be matched
without extending the physical feature below its endpoint.

Four persistent parents describe this synthetic neighborhood. That number
is not a universal bound for an entire pocket, and preparing a witness for
one radius does not establish later radius changes on the same prepared
operand.

A possible lower transition interpolates between sharp and treated section
maps :math:`f_0,f_1`:

.. math::

   G(u,v,t)=\bigl((1-t)f_0(u,v)+t f_1(u,v),\;z_0+ht\bigr).

The interpolation is between Euclidean maps. For rational maps
:math:`f_i=N_i/D_i`, its numerator is
:math:`(1-t)N_0D_1+tN_1D_0`, with denominator :math:`D_0D_1`.
Linear interpolation of unrelated homogeneous control nets need not give
that map. A construction must justify its chosen representation.

Public coupling and its evidence
--------------------------------

The transaction prepares the matching lower support interfaces, transfers
the exact changed traces, and verifies all affected interfaces and
orientation. The original and edited lower cap have the same single
simple oriented outer contour. A local oriented 3-ball check, including
edge and vertex links, supports the lower material-coverage argument
within the admitted construction. Replaying the operand reproduces the
native parent controls, knots and topology. The operation retains parent
IDs and count, preserves the physical material below the floor, and adds
the conic co-edge to the visible floor contour.

Adaptive trace partition
~~~~~~~~~~~~~~~~~~~~~~~~

A contact can move to a parameter that differs from a prepared support
break. The adaptive trace candidate maps both sides' interior knot breaks
into the same oriented interface rectangle. It forms their union, maps it
back to the two tangent domains and refines each interior break to the
corresponding tangent degree. The restriction on the source side is
temporary. Refined support knots persist in the existing parent and
propagate through a support-to-floor interface when they fall strictly
inside that partial trace. The transfer then compares and copies exact
compatible Bézier terminal rows.

The mapped intervals use the interface's tangent permutation, reversals
and affine scale. A difference in span count can therefore be resolved by
exact refinement while preserving source geometry, parent IDs and
interface regions. An incompatible tangent degree, homogeneous gauge or
bounded encoding still yields a refusal.

Geometry and scope
~~~~~~~~~~~~~~~~~~

The selected upper fold has strict span Jacobian certificates. The
coupled lower result allows a declared order-one singular boundary stratum;
the report names its parent-domain span and locus. Analysis admissibility,
integration near the singularity and solver accuracy require separate
evidence for the intended basis.

At ``b78ea3c``, the symmetric chamfer cleared the upper fold certificate
and refused with ``InteractionWithFeature`` when the lower support span
partition differed. The earlier atomic-refusal regression checks the
returned operand bytes. The exact refinement candidate at ``96a7c35``
admits that rectangular chamfer. The public test checks both trace-transfer
steps and their knot multiplicities, compares signed volume with an
independent straight-section oracle, and checks parent IDs, interfaces,
lower coverage, replay and an atomic oversized replacement refusal.

The companion fillet test applies the admitted radius, replaces it at half
that radius, and compares the stored parents and interfaces against a direct
edit from the prepared source. It verifies exact replay, stable parent
identities, unchanged unrelated controls and the fixed lower material
boundary. An independent stored-conic integral bounds the replacement's
signed volume change from the preceding state.

The composed workflow records acceptance or typed refusal per case as
exploration. General floor topologies with multiple cap loops, curved
boundaries, intersecting edits and host integration remain open. See the
project status for the tested replacement scope.


Evidence and implementation status
-----------------------------------

The
`termination design note <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/plans/2026-12-01-embedded-edge-terminations.md>`_
records the interface obligation and the Q12 layout decision. The
`multilayer preparation tests <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/tests/embedded_edge_multilayer.rs>`_
exercise coordinated axial preparation. The
`public transaction tests at the combined review <https://github.com/jeffwitz/SolidCraftTrivariate/blob/b78ea3c4cd4104c12a5204f780799a6018158972/tests/references/embedded_multilayer_operations.rs>`_
exercise the isolated fillet and known chamfer refusal through the public
request API. They include an independent stored-conic volume oracle and
verify the complete set of affected parents.

The
`adaptive rectangular chamfer test <https://github.com/jeffwitz/SolidCraftTrivariate/blob/96a7c359e529a1203ff5efc1818f31e14fe838e2/tests/references/embedded_multilayer_operations.rs>`_
checks the accepted transaction after exact common refinement.


The
`L6a research snapshot <https://github.com/jeffwitz/SolidCraftTrivariate/tree/6cc365934ca3774954b0ba62d25075fca6632881>`_
contains early synthetic witnesses in
``tests/support/embedded_edge_termination.rs``. The full
`L6a construction checkpoint <https://github.com/jeffwitz/SolidCraftTrivariate/blob/b78ea3c4cd4104c12a5204f780799a6018158972/docs/cad/embedded-edge-operations/termination-l6a.md>`_
records the public implementation and the scope of the evidence.
See :doc:`proof-contract` for the distinct geometric, regularity and
analysis obligations.
