# Proposal: persist circular blind pockets in native history

Status: **proposal only; not approved or implemented**. This document does not
authorize changes to the production history model, sidecar codec, or plugin.

Context: S4.4 §11 requests native-history replay, save/reopen, replacement,
and later edge treatment for circular blind pockets. It explicitly leaves
the choice of a persistent construction-mode field for owner review.

## Existing contracts

`NativeHistory` in `src/section_patches/native_history.rs` stores ordered
`NativeOperation`s. Today the enum has only `CapTreatment` and `ThroughCut`
(lines 52–60). `NativeHistory::push_operation` applies a typed request to the
current state; `replace_operation` replaces one request and replays its
suffix; `remove_with` and `rebase` use the same replay mechanism. The central
`apply` function dispatches through cuts to `through_cut` and cap edits to
`edit_cap` (lines 245–326). It is the natural operation-level integration
point.

`CircularBlindPocket` in `src/section_patches/through_cut/blind.rs` already
contains exact `Q` values for the circle centre, radius and depth, plus
`contour`, `operation_id`, `entity`, and `PocketEntry`. The exact
`PocketFrame` is a separate constructor argument (origin, two axes and
normal). `blind_pocket` currently validates one isolated, single-span
quadrilateral prism with no interfaces or embedded edges. Construction mode
is currently automatic in the public entry; `CompactOnly` and `RegularOnly`
are comparison modes, and `BlindPocketEdit::construction` reports the
selected `CompactCoons` or `RegularNine` result.

`NativeFeature` in `src/section_patches/native_feature.rs` holds a base
`SectionHistory`, a `NativeHistory`, and a UUID. The sidecar `native_feature_v1`
contains the section definition, ordered edits, one materialized body, its
digest, and a certificate `context` (`to_json`, lines 291–302). Reading checks
the exact top-level key set, schema, body digest and recorded edit presence.
When `context` differs, `from_json` rebuilds from the definition through
`replayed`; otherwise it restores the body cache. `definition_body` also
replays the definition for audit. The body is therefore a checked cache, not
the operation definition.

The S4.2 decision `docs/decisions/2026-12-07-typed-native-operations.md`
approved typed-operation persistence as an additive `kind` extension to
`native_feature_v1`, without a schema bump. The codec in
`src/section_patches/native_edit_json.rs` has exact per-kind key sets. It
recognizes `cap_treatment` and `through_cut`; S3 records without `kind` are
read only as cap treatments, while unknown kinds are refused. A blind pocket
therefore needs its own kind and parser branch; it must not be encoded as a
through cut, whose contract is explicitly `direction = into_material` and
`extent = through_all`.

The current sidecar lifecycle is already suitable for a new typed operation:
plugin `section_edges::load` reads the UUID/revision reference and verified
sidecar; `publish` writes and reads back an immutable revision, exports the
native body and embeds the new reference; `section_import` verifies that the
referenced sidecar reproduces the selected STEP feature. The through-cut
adapter (`section_edges::native_through_cut`) builds a typed request and calls
`NativeFeature::through_cut`; the host timeline is updated only after
construction and publication succeed. A blind-pocket route should follow
this kernel/adapter split and keep all construction in the library.

## Proposed minimal operation definition

Add a distinct request type and `NativeOperation::BlindPocket { request }`.
The persisted edit should identify the operation's semantic source, its exact
profile, entry side, direction, extent, and created design contour. A
candidate payload is:

```json
{
  "kind": "blind_pocket",
  "request": {
    "sketch_feature": "<host feature identity>",
    "entities": ["<circle entity identity>"],
    "source": {
      "parent": "<native parent identity>",
      "entry_region": "<semantic design face identity>"
    },
    "profile": {
      "kind": "circle",
      "centre": [{"numerator": "...", "denominator": "..."},
                 {"numerator": "...", "denominator": "..."}],
      "radius": {"numerator": "...", "denominator": "..."}
    },
    "direction": "into_material",
    "extent": {"kind": "blind", "depth": {"numerator": "...", "denominator": "..."}},
    "pocket": {
      "contour": "<design contour identity>",
      "operation_id": "<operation identity>",
      "entity": "<wall lineage identity>"
    }
  }
}
```

The circle coordinates should be in the exact local chart of the identified
entry face. The entry region resolves the parent and `PocketFrame` from the
current native state; this makes replacement follow the intended face when
the state before the pocket is replayed. The resolver must prove the face is
unique and derive the frame exactly. If that cannot be done unambiguously, the
operation refuses. A host face name alone is not sufficient identity; the
plugin must retain the sketch/face dependency and verify it against the
semantic native region using the existing host-match contract.

If the native design-face resolver cannot yet produce the frame uniquely,
the first implementation may add the exact frame to the request as an
explicit, quantized witness. In that case replay must also verify that the
frame still lies on the recorded semantic face. It must not silently reuse a
stale world frame after the source face moves.

Rationals should use the existing `q_json` / `q_from_json` representation
(decimal numerator and positive denominator strings). Reuse the shared codec;
do not add a pocket-local rational format.

## Construction-mode decision requested (D-N5)

The owner asked whether the compact/regular construction mode should become
persistent. Three choices are available:

1. **Persist only the geometric request and deterministic policy.** Replay
   calls the public automatic constructor, which tries the compact map and
   uses the regular fill only for the already specified compact-candidate
   failure classes. This keeps the operation a definition, not an instruction
   to preserve a particular partition. To prevent a code change from
   silently altering a cached result, the native-feature replay context must
   include the blind-pocket selector/construction version; a context change
   rebuilds the sidecar body from the request and certifies it. The selected
   path remains available in the transaction report, not in the operation
   request. **Recommended.**
2. **Persist the selected result (`compact_coons` or `regular_nine`) as
   `NativeEdit` metadata.** This makes the path visible after reopen and
   allows audits to compare the recomputed path. It must remain result
   metadata, never an input that bypasses automatic certification. It adds a
   field and compatibility rule to the `native_feature_v1` edit codec; older
   readers already reject unknown operation kinds and cannot consume this
   capability until upgraded.
3. **Persist the chosen path as an operation input.** This forces old
   partition layouts on replacement/replay, but turns a diagnostic result
   into geometry-defining state and would require exposing forced modes beyond
   tests. It can block replay when that forced path no longer certifies. Not
   recommended.

The request itself should not contain a UI-selectable construction mode.
Owner decision requested: approve option 1, or choose option 2 if the selected
path must be auditable in reopened history. No path is authorized by this
proposal.

## Replay and compatibility implications

- `NativeHistory::apply` must add a blind-pocket branch; the stored operation
  is applied to the state after all earlier requests. The request's source
  region is resolved again on that state, and the same exact circle, entry,
  direction and depth are used. A refusal leaves the prior history unchanged.
- `NativeFeature` needs an atomic add/replace API for the pocket operation.
  `NativeHistory::replace_operation` already replays the suffix from the
  prefix state. A later cap edit can then be replayed against the pocket
  result if its semantic design surface remains present.
- `check_edits_present` must verify the pocket wall and floor regions in the
  materialized body. The pick resolver must expose the pocket's design wall
  for later treatments without exposing internal Coons singularities as
  design edges.
- `SectionSource::rebuild` currently rebuilds only section recipes, cap
  treatments and through cuts (`native_feature.rs`); `cut_rebuild::section_inputs`
  has no blind-pocket representation. Until a recipe rebuild for blind
  pockets exists, a later operation requiring `section_rebuild` after a blind
  pocket must refuse atomically with a precise unsupported-rebuild reason.
  It must not drop the pocket or rebuild a different definition.
- New sidecars remain `native_feature_v1` only if the owner accepts the
  additive `blind_pocket` kind under the existing S4.2 policy. Existing S3
  key sets remain readable; through-cut records remain unchanged. Older
  readers will refuse the new kind rather than misread it. If the owner
  requires old readers to open these sidecars, that is a separate format
  compatibility decision and likely requires a versioned schema or a
  capability gate.
- The reference in the STEP remains `native_feature_ref_v1`; UUID, revision
  digest and host-feature binding are unchanged. Each successful operation
  writes a new immutable sidecar revision and publishes the STEP/reference
  transactionally. Undo/redo continues to point to previous digests.

## Acceptance conditions before implementation

1. Owner approves the additive `blind_pocket` operation kind and resolves
   D-N5 (option 1 or option 2 above).
2. A unique semantic entry-face/source resolver is specified. Any explicit
   frame witness is checked against that face.
3. Same-state replay reconstructs the same body digest and parent identities.
4. Replacing/removing an earlier edit and replaying the pocket succeeds or
   refuses atomically when its target no longer qualifies.
5. A pocket followed by an edge treatment survives save/reopen, undo/redo and
   exact native audit; internal parametric singularities do not become host
   design entities.
6. A section rebuild after a pocket is refused atomically until a complete
   pocket-aware rebuild path is implemented.

This proposal is documentation only. It authorizes no production or plugin
work and changes no schema.
