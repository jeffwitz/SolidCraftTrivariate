Embedded design edges and local treatments
==========================================

An embedded design edge is a physical sharp edge carried by an interior
knot of one parent's exterior side. It is not necessarily a seam between
two persistent volumes. The planner prepares a folded support around that
edge so that rounding it later can change the outer geometry while keeping
the support's unaffected interfaces exact.

Here *embedded* describes where the design edge lies in the parent
parameterization. It does not mean an immersed background discretization.
The material is still constructed from explicit trivariate maps.

.. figure:: ../_static/kernel-figures/embedded-edge.svg
   :target: ../_static/kernel-figures/embedded-edge.svg
   :alt: A folded parent carries a sharp corner at an internal knot; the same prepared support carries a chamfer or fillet while its inner boundary stays fixed.
   :figclass: kernel-figure

   A section explains the prepared-support idea. Sweeping this drawing is
   valid only for the admitted translation-prism family; it does not prove
   a general three-dimensional corner construction.

Prepare the support before editing the feature
----------------------------------------------

The admitted source is an audited material complex with design-face
lineage. Preparation identifies the complete material fan around a sharp
extrusion edge, including sectors hidden from the exterior shell. It
reorganizes that neighborhood into folded supports and residual material,
then fuses compatible cells into native NURBS parents. This preparation
preserves the original material. A changed partition has an explicit
construction reason and recorded provenance.

Each folded parent has a direction along the section profile, an
interior-to-exterior direction, and an axial direction. The sharp corner is
an internal C0 knot along the outer profile. The inner profile and the two
radial ends form interfaces that subsequent local edits must preserve.
The chosen support width supplies a geometric size domain for the feature;
it is not a promise that every radius fits.

Source admission uses complete rational tensor identities to recognize
planar translation prisms, including degree-elevated representations. Four
matching corner samples would not establish prismaticity. For the admitted
templates, strict section determinants, oriented boundary cancellation and
a simple degree-one source boundary support the material-coverage argument.
The source must already be a valid material complex.

One contact basis for sharp, chamfer and fillet states
------------------------------------------------------

An edit computes contacts strictly inside the allocated outer rails,
elevates to degree two as needed, and inserts the contact knots exactly.
The chamfer uses a quadratic representation of a straight chord; the fillet
uses the corresponding rational conic. They share the degree-two contact
basis, allowing replacement by changes of controls and weights within the
same prepared parents.

The implementation reparameterizes the outer straight tails to use canonical
contact parameters. It preserves the inner side and radial section ends
as maps, not just as point sets. The old crease is removed only if exact
whole-parent knot removal succeeds. Collinear inner controls alone are
insufficient: their parameter speeds must agree too. Otherwise the crease
remains in the representation.

For degree :math:`p` and internal multiplicity :math:`m`, the generic spline
space guarantees continuity :math:`C^{p-m}`. The current degree-two contact
basis retains multiplicity two, including for the fillet. Its specially
constructed fillet map nevertheless has matching contact derivatives,
checked by complete homogeneous identities across all control rows. A
particular map can be smoother than the minimum its basis guarantees.
This does not make arbitrary fields in that basis C1, nor remove all
interfaces between parents. IGA qualification is a separate task.

The invariant is the prepared parent set
----------------------------------------

After preparation, admitted operations retain all parent IDs. Unrelated
parents remain unchanged. Semantic selection uses the original design-face
pair and piece index, which remain available after the sharp edge has been
rounded. Replacement reconstructs the selected edge from its prepared
baseline while preserving other edited parents. The volume change is
reported relative to the preceding state.

This locality has a physical limit. Axial cap maps change when the requested
material changes. An exterior cap can change with the boundary; an internal
cap needs a coherently edited neighbor or a qualified termination. Keeping
an incompatible neighbor and accepting a gap is never an option. That is
why a blind-pocket floor is a separate problem, described in
:doc:`pocket-terminations`.

Acceptance is more than a successful local profile
--------------------------------------------------

The current native route admits complete straight extrusion-parallel chains,
rational orthonormal metric frames and positive axial translations. It
checks positive weights, monotone tails, exact contacts, every edited span's
regularity, unchanged interfaces and construction-specific material change.
A swept contact triangle bounds changed material. For a concave,
material-adding edit, clearance from other current parents must also be
proved. The conservative hull check may refuse an otherwise possible edit.

The public transaction records an immutable source snapshot, preparation
policy, operation history and canonical native body. Audit reconstructs
those stages and compares knots, controls, topology and lineage. A refused
operation preserves the previous model. STEP export uses a temporary
compatibility view after replay; it does not replace the canonical parents.

Unrelated curved parents can pass through unchanged. That is not evidence
of a general curved-NURBS-edge operator. Top/bottom edges, arbitrary curved
chains, three-edge vertex blends and pocket-floor terminations retain
separate qualification gates. This native regular capability has an empty
singular set; the broader geometry policy also allows declared boundary
singularities when their physical validity is proved.

Evidence and implementation
---------------------------

The authoritative
`embedded-edge capability <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/embedded-edge-treatments.md>`_
implements the
`embedded-edge decision <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/decisions/2026-12-01-embedded-sharp-edges.md>`_.
Local map construction lives in
`nurbs_fold_edit <https://github.com/jeffwitz/SolidCraftTrivariate/tree/main/src/nurbs_fold_edit>`_;
whole-body transactions, clearance and replay live in
`embedded_edge_edit <https://github.com/jeffwitz/SolidCraftTrivariate/tree/main/src/embedded_edge_edit>`_.
The
`integration report <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/cad/embedded-edge-operations/validation.md>`_
records 50 generated workflows and 200 accepted transactions in its completed
qualification campaign. The
`fold tests <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/tests/nurbs_fold_edit.rs>`_
and
`public-operation tests <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/tests/embedded_edge_operations.rs>`_
connect those claims to exact derivative identities, preserved parents,
replacement and replay. The recorded campaign establishes its admitted
family, not universal corner coverage.
