# D12: serialize collapsed-face topology explicitly

**Status:** Approved by the owner on 2026-11-30. The additive field is emitted
only when the model has collapsed faces.

## Context

The current collapsed-corner capability records one tensor face whose image is
a positive-weight curve. Such a face is neither a two-dimensional interface
nor an exterior boundary face. The block controls and the ordinary incidence
lists are sufficient to recompute it, but the serialized topology currently
records only `interfaces` and `exterior`. Recording the classification makes
this supported singular topology auditable without treating the collapsed face
as a shell face. This format decision does not narrow D4: point-image faces and
other singular loci remain possible CAD representations in principle, but need
their own incidence and physical-validity treatment before this schema can
record or audit them.

## Decision

For models that contain at least one collapsed face, add a `collapsed_faces`
array to the serialized `topology` object. Each entry contains the block ID,
fixed `BlockSide` axis and side, and the tangential block axis that collapses.
Entries are sorted by block ID, fixed axis, side and collapsed direction. Curve
controls are derived from the block net and are not duplicated in JSON.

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
- Collapsed faces remain absent from `interfaces`, `exterior`, boundary-shell
  faces, and selection inventories.
- The serialization does not qualify geometric validity, map regularity or
  analysis admissibility; those remain separate audit results.
- The current incidence implementation refuses a face whose image is a point
  because this collapsed-face representation only stores curve-image faces.
  That is an implementation boundary, not a claim that every such physical
  solid is invalid and not an IGA-based refusal. Point-image collapse needs a
  shell-incidence representation and a geometric proof appropriate to its
  construction before admission.
- The owner approved this additive, nonempty-only field; no schema-tag bump or
  required empty array is needed for this derived audit metadata.
