# Decision: storage of native edit histories (amends decision A, applies D3)

Date: 2026-12-07. Status: **approved by the owner** (S3 integration brief,
2026-12-07: D-S3.1 sidecar with immutable revisions, D-S3.2 reported
rebuild fallback, D-S3.3 plugin UUID), with the precisions recorded in
"Approved decisions" below. The implementation of D-S3.3 (flat names,
claims, binding on first edit) was **validated by the owner** at the S3
integration (2026-12-07, `main` `9ce6c21`).
Amends: `docs/decisions/2026-12-06-native-edit-history.md` (option A,
approved). Applies: D3 in `docs/STATUS.md` (native operand in a sidecar of
the document companion directory, keyed by host feature identity and
content hash; the STEP carries only the key and the hash).
Context: embedded cap contract §4d; owner review of the overnight handoff.

## What exists now (library, branch `claude/overnight-s3`)

- `section_patches::edit_cap(body, selection, operation)`: native cap edit
  of a `NurbsBody` without recipe or planner (lines, exact arcs, certified
  splines, several contours of one cap, composition on earlier edits).
- `section_patches::NativeHistory`: base body + ordered `NativeEdit`s, native
  state per prefix, replacement/removal by native replay, atomic refusal.
  In memory only.
- The plugin still stores `section_history_v1` in the STEP and rebuilds
  through the planner (`edit_engine = section_rebuild`).

## Proposed model

1. **Parametric definition (decision A, unchanged in substance):** the base
   feature (section recipe and vertical-edge steps, built once by the
   planner) and the ordered list of native edits
   (`{wall_feature, cap, operation}`; `changed` recorded for diagnostics).
2. **Location (D3):** a sidecar file in the companion directory,
   `native/<feature key>.json`, holding the definition **and one
   materialized native state** (the current body), each with its SHA-256
   digest (`src/digest.rs`) and the validation context of its certificates
   (`jacobian3::context()`). The import STEP carries only
   `{feature key, sidecar digest}` in its embedded model.
3. **Amendment to A:** A rejected storing the treated body ("the document
   grows with each edit"). The proposal stores **one** current state, not
   one per edit, replaced at every edit; the definition remains the
   source of truth: on any mismatch (digest, context, or the STEP's
   boundary vs the stored state), the state is rebuilt from the definition
   and certified again.
4. **Edit:** read the current state from the sidecar (digest checked), apply
   `edit_cap`, certify, write the new state and the appended definition,
   update the STEP key/digest. No planner, no replay of earlier edits.
   Replacement or removal of edit `k`: replay from the base (or a cached
   prefix) natively, atomically.
5. **Format:** `native_edit_history_v1` (sidecar schema) replaces
   `section_history_v1` in the STEP for imports created after the switch
   (owner rule: no backward compatibility; older imports are re-extruded).

## Decisions needed from the owner

1. **Approve the amendment** (store one materialized native state in the
   sidecar, bound by digest and context), or keep A strictly (replay every
   native edit from the base at each command: simpler format, slower).
2. **Bodies the base plan cannot carry.** The native editor refuses an edit
   whose map folds on the base partition (exact witness, e.g. the owner
   part's chamfer 1 mm + spline fillet 2 mm: `native_cap_cell_folds`).
   Options:
   - (a) refuse (strict embedded; that mixed case is refused until the
     interior field is improved, see the plan-pinning blocker);
   - (b) fall back to the section rebuild on another plan variant, reported
     `edit_engine = section_rebuild`, `partition_change = repartitioned`;
     the sidecar then records which engine built each state;
   - recommendation: (b) during development (no loss of what works today,
     always reported), (a) as the target once the interior field work
     lands.
3. **Sidecar key:** the host feature id plus the content digest (D3 text),
   or a plugin-generated UUID stored in the STEP model (survives host
   feature renumbering).

## Not changed by this proposal

Tolerances, WASM fuel and deadline, plugin permissions (the companion grant
already exists), the paused items (large facing treatments, P5).

## Approved decisions (owner, 2026-12-07)

**D-S3.1 Storage.** The sidecar holds the parametric definition and one
materialized `NurbsBody` of the current revision (a certified cache of the
state the definition defines, never a second definition). Revisions are
**immutable and addressed by their SHA-256 digest**
(`native/<uuid>/<digest>.json` in the companion directory; implemented
flat as `native-<uuid>-<digest>.json`, see below), so an older
timeline state (undo/redo, a reopened older document) still finds its
revision. Publication is transactional: write the new revision, validate,
then publish the new reference in the host; a failure never destroys the
previous revision. Orphaned revisions are removed only once no document or
undo state can reference them (the plugin's file grant can read and write
but not list or delete: cleanup is a later host-side tool; orphans are
harmless). The model stays extensible to material addition and removal
(S4).

**D-S3.2 Fallback.** When the native edit is refused because the map folds
or cannot be certified on the existing partition
(`native_cap_cell_folds` / `native_cap_cell_inconclusive`), the whole
definition up to and including this edit is rebuilt by the section path on
another plan variant, only if that rebuild keeps every earlier edit; it is
reported `edit_engine = section_rebuild`, `partition_change`, and
`fallback_reason`; never presented as native. Otherwise the edit is
refused atomically.

**D-S3.3 Identity.** A stable UUID assigned by the plugin to each native
feature (derived from a digest of the first revision and the host context,
RFC 9562 version 8 layout); the host feature id is kept in the reference to
check the association. A reference bound to another host feature (a
duplicated feature or a copied document) is never edited in place: the
first edit gives the copy its own UUID (controlled duplication). Reference
in the host document: `native_feature_ref_v1` `{uuid, revision,
host_feature}`. No backward compatibility (D7): imports with
`section_history_v1` are re-extruded.

Schemas: `native_feature_v1` (sidecar revision), `native_feature_ref_v1`
(host reference), `native_feature_identity_v1` (identity claim, below),
implemented in `src/section_patches/native_feature.rs`.

### Implementation of D-S3.3 (2026-12-07, validated by the owner, integrated in `main` `9ce6c21`)

- **Flat sidecar names.** The desktop host writes a plugin file only into
  an existing folder ("its folder does not exist"; the headless CLI creates
  it) and the plugin's file interface cannot create folders, so the
  revisions are `native-<uuid>-<digest>.json` and the claims
  `native-<uuid>-identity.json` at the companion root (found by the GUI
  reception; the nested layout of D-S3.1 failed there on the first write).

- **No host entropy.** The plugin world imports only `commands` and `files`;
  no granted command returns a document identity or random data. The host
  has a `clock` permission, not granted to this plugin (changing the
  permissions needs the owner's approval).
- **Uniqueness by claim.** A UUID is allocated by `allocate_uuid`: the
  sequence derived from the seed (`seed`, `seed|1`, ...) is probed in the
  companion directory and the first UUID without an identity claim
  (`native-<uuid>-identity.json`, schema `native_feature_identity_v1`) is
  claimed (written and read back). UUIDs are unique among the features
  allocated in one companion directory; they are not claimed to be
  globally unique.
- **Binding on first edit.** The first revision is written before the host
  inserts the feature, so its reference has `host_feature = null`. The
  first edit binds it under a newly claimed UUID derived from (UUID, host
  feature id) (`identity = bound`). A feature pasted, or a document copied,
  before any edit therefore gets its own identity at its first edit; a
  reference bound to another feature id is duplicated (`identity =
  duplicated`); otherwise `kept`.
- **Copies of an edited document** keep the same UUID (same lineage: the
  host gives no way to tell the copy from the original). Their revisions
  stay content addressed and immutable and no file is ever rewritten, so an
  edit of one copy cannot change the definition, the reference or the
  revisions of the other (tested in SolidCraft:
  `scripts/headless_plugin/identity.py`).
- **Scope of uniqueness.** Exactly what is demonstrated: unique within one
  companion directory; no global uniqueness is claimed. Two copies of an
  edited document may share an identity lineage; their revisions stay
  independent and immutable (accepted limitation of this version).
- **Permissions unchanged.** The plugin gets neither the clock nor a random
  source; adding one needs a new owner decision.
- **Verification on read.** Every edit and reopen checks the revision's
  SHA-256 digest, the certificate validation context, the reference UUID
  and host feature; the audit (`audit-native-feature`,
  `scripts/check_native_feature_document.py`) also rebuilds the state from
  the definition and compares the stored body's STEP with the displayed
  import byte for byte. Earlier revisions are kept for undo/redo.
- **Orphan cleanup policy (future host tool, deferred).** No automatic
  deletion while a document or a history state may reference a revision. A revision or claim may be
  deleted only when no saved document, no open session and no undo/redo
  state references its UUID and digest: scan the documents of the profile
  (embedded `native_feature_ref_v1` references), keep every revision
  reachable from them, keep every claim with a kept revision, and delete
  the rest only on explicit user request. The plugin itself never deletes
  (its grant cannot list or delete).
