# Decision: persist blind-pocket geometry, not its partition strategy

**Status:** Approved by the owner on 2026-12-09.
**Scope:** Add circular blind pockets to the existing `native_feature_v1`
typed-operation history.

## Decision

Persist the geometric definition of a blind pocket as an additive
`blind_pocket` operation in `native_feature_v1`. The request records the exact
circle, depth, entry direction, sketch dependencies, exact frame, persistent
host face anchor, and the canonical design-face identity derived from the
host-face ordinal through kernel lineage. On first application the kernel
normalizes the entry-region identity and semantic parent hint. On replay both
are preferences only: the kernel resolves and verifies the face lineage,
entry side, frame and unique admissible parent again, preferring the recorded
region and parent when they remain valid. A stale preference does not block a
valid re-resolution, and neither hint is an array ordinal or a trusted lookup.

The representation strategy is not part of the design definition. The kernel
chooses the certified compact five-parent construction first and may use the
certified regular nine-parent construction only under the existing fallback
rules. Neither choice is serialized in the operation or sidecar result.
`NativeFeature` reports the selected construction transiently for the current
transaction. The validation context records a blind-pocket selection-policy
version only for histories that contain a pocket, so older sidecars without a
pocket retain their existing context value.

The current body remains a certified cache of the operation history. Sidecar
revisions remain immutable and content addressed. A pocket replacement is
applied to a cloned history and commits only after every later operation has
replayed successfully. If a later operation needs a section rebuild that
cannot reproduce a blind pocket, the rebuild refuses atomically instead of
dropping or converting the pocket.

The floor design identity is derived canonically as
`feature/<contour>/floor`; the opening wall identity is
`feature/<contour>/wall`. Reopen validation checks both identities and their
`operation_id`, role and sketch-entity lineage. An opening-rim treatment uses
the existing typed cap-treatment operation and is dispatched to
`edit_blind_pocket_opening_rim` when its wall belongs to a persisted blind
pocket. The saved frame is revalidated before the edit.

## Consequences

- No new sidecar schema is introduced; `blind_pocket` is an additive operation
  kind in `native_feature_v1`.
- The host adapter persists its exact face anchor and asks the kernel to map
  the host ordinal to canonical design lineage. The host does not inspect
  NURBS controls or select a parent geometrically.
- Replacing pocket depth or radius replays the suffix atomically. A treatment
  that no longer fits refuses the transaction and preserves the prior
  revision.
- Connected-body use is admitted only when kernel resolution and the native
  operator identify one admissible parent and preserve the other parents.
- Section rebuild after a pocket remains explicitly unsupported until the
  rebuild path can reproduce pocket definitions.

## Rejected alternative

Do not persist a `compact_coons`/`regular_nine` mode. That is an implementation
choice, not user design intent; pinning it would make later certified
construction improvements change the persistent feature contract.
