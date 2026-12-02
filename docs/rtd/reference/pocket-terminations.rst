Pocket-floor terminations: a coupled construction
=================================================

.. important::

   Pocket-floor termination is an exploratory construction, not a qualified
   operation in ``main``. The integrated native path correctly refuses an
   unmatched edited cap. The synthetic W/F/R witness described below is
   evidence for investigating a layout, not a completed real-pocket,
   transaction or SolidCraft integration.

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

What still needs to be established
----------------------------------

Even if both endpoint sections are regular, every intermediate section
must be checked. For the displayed transition,
:math:`\det DG=h\det D_{u,v}f_t`; this is a useful reduction, not an automatic
positivity proof. Exact outer traces, consistent interface orientation,
coverage and nonoverlap of the complementary lower parents are also needed.
Positive local determinants alone do not establish the union's global
material identity.

The regular layout and a layout with declared boundary collapse remain
different possible constructions. The geometry-first policy permits the
latter only with the corresponding physical validity argument. Neither
option receives automatic IGA admissibility. A production operator must
also preserve semantic endpoints, support repeated edits and replacement,
reject nearby-feature interference atomically, and replay the complete
canonical body.

Evidence and implementation status
-----------------------------------

The main-branch
`termination design note <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/plans/2026-12-01-embedded-edge-terminations.md>`_
records the interface obligation and Q12 layout decision. The integrated
`multilayer tests <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/tests/embedded_edge_multilayer.rs>`_
exercise coordinated preparation and refusal of unresolved floor interaction.

The pinned
`L6a research snapshot <https://github.com/jeffwitz/SolidCraftTrivariate/tree/6cc365934ca3774954b0ba62d25075fca6632881>`_
contains a synthetic fillet/chamfer witness in
``tests/support/embedded_edge_termination.rs`` and its supporting proof
helpers. Its report is
`termination-l6a.md <https://github.com/jeffwitz/SolidCraftTrivariate/blob/6cc365934ca3774954b0ba62d25075fca6632881/docs/cad/embedded-edge-operations/termination-l6a.md>`_.
This remains a research result: helper corrections and a complete coverage
argument must be resolved before treating it as production certification.
A real closed pocket, semantic bookkeeping and public transaction/replay
integration are further obligations. The distinction keeps a promising
layout visible without weakening :doc:`proof-contract`.
