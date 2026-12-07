# Proposal: storage of native edit histories (amends decision A, applies D3)

Date: 2026-12-07. Status: **proposed, awaits the owner**. Nothing in the
plugin depends on it yet.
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
