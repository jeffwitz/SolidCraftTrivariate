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

.. figure:: ../_static/atlas/round.svg
   :class: atlas
   :alt: Normal sections comparing a sharp edge, an equal setback chamfer and a tangent circular fillet.

   The two tangent points of the quarter circle have the same setbacks as the straight bevel. The green dashed radii meet at the center. This section alone does not determine the termination at a vertex.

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

Adaptive contact parameters on the prepared folds
-------------------------------------------------

The edit computes exact contact parameters independently on the two outer
rails, using the requested size and the geometry of the prepared reference
fold. The two parameters can move between requests. The chamfer restricts
the straight chord at the original crease with a common affine parameter
speed. Exact half-plane constraints keep inner contacts on the material
side of the chord and place the join inside both inner-rail half-planes.
The fillet uses a rational conic with exact contact derivatives. Both
operations use degree two and multiplicity two at the contacts.

Each straight outer tail is reparameterized to meet the new contact. The
inner side and the two radial section ends preserve their exact maps.
The original crease is removed only if exact whole-parent knot removal
succeeds. The removal also depends on the parameter speeds of collinear
inner controls. Otherwise the crease stays in the stored representation.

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
baseline while preserving other edited parents. A replacement must match
the control net, knot vectors and shape of a direct edit from that baseline.
Storage size can change with the request and remains independent of the
number of prior replacements.

The signed volume change is measured from the preceding accepted state.
The construction report lists all affected parent IDs in
``affected_blocks``. On this native path, ``knot_closure_size`` counts
additional knot values, including multiplicity, on propagated parents
relative to that preceding state. The directly selected fold parents
remain in ``affected_blocks``; their own contact knots are intrinsic to the
edit. An isolated fold edit has zero knot closure. A pocket-floor fillet can
have positive closure when matching the neighbor traces adds knots.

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
chains and three-edge vertex blends retain separate qualification gates.
The vertically swept fold uses a strict span certificate. The pocket-floor
support can have a declared boundary singularity with a separate physical
validity argument. See :doc:`pocket-terminations` for the tested floor
scope.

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
