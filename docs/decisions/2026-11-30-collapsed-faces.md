# D12: serialize collapsed-face topology explicitly

**Status:** Approved by the owner on 2026-11-30. The additive field is emitted
only when the model has collapsed faces.

## Context

The collapsed-corner capability records parameter faces whose image is either
a positive-weight curve or one point. Neither is a two-dimensional interface
or an exterior boundary face. The block controls and ordinary incidence lists
are sufficient to recompute these images, but the serialized topology records
only `interfaces` and `exterior`. Recording the classification makes this
singular topology auditable without treating the collapsed face as a shell
face. This format decision does not narrow D4: other singular loci remain
possible CAD representations when their physical geometry is established.

## Decision

For models that contain at least one collapsed face, add a `collapsed_faces`
array to the serialized `topology` object. Every entry contains the block ID
and fixed `BlockSide` axis and side. Preserve the approved curve-image record
shape (`direction` for the collapsed tangent axis). A point-image entry uses
`image: "point"` and the canonical positive-weight homogeneous control
`[Xw,Yw,Zw,w]`; this point is derived from the block net and is recomputed by
audit. Entries are sorted by block ID, fixed axis and side.

When the array is empty, omit the property. This preserves the exact serialized
topology of all existing non-collapsed models. The model-family schema tag is
unchanged because this is derived audit metadata, not a new geometry input.
The audit recomputes the list from the control nets and rejects missing,
extra or altered entries for a collapsed model.

This is an additive extension for current readers; third-party readers that
reject unknown topology properties must be updated before consuming a model
with collapsed faces. No old model migration is required.

## Consequences

- Existing models without collapsed faces retain byte-identical topology JSON.
- Existing curve-image records keep their approved JSON shape. Point-image
  records use the additional `image` and `control` fields.
- Collapsed faces remain absent from `interfaces`, `exterior`, boundary-shell
  faces, and selection inventories.
- The serialization does not qualify geometric validity, map regularity or
  analysis admissibility; those remain separate audit results.
- Point-image faces are recorded as singular parameter data and omitted from
  the two-dimensional shell inventory. The current point-face certificate
  factors the Jacobian numerator by the forced second-order boundary factor
  and proves local orientation when the remaining quotient is strictly
  positive. A higher-order zero or unresolved boundary sign is reported as
  indeterminate, not as geometric invalidity. The exact cone witness also
  supplies its own inverse and shell-coverage argument; the local quotient
  certificate alone does not establish injectivity or material coverage for
  arbitrary point-collapsed maps.
- The owner approved this additive, nonempty-only field; no schema-tag bump or
  required empty array is needed for this derived audit metadata.
