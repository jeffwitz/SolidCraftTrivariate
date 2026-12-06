# Decision: stored edits are a history of native edits on a base body

Date: 2026-12-06. Status: **approved by the owner** (option A, 2026-12-06:
"A, c'est la base de tous les modeleurs paramétriques").
Context: embedded cap contract `docs/plans/2026-12-06-embedded-cap-contract.md`, S3.

## Decision

The plugin stores, in the STEP embedded model of a native import, a
**feature history**, never a frozen treated body:

1. the **base feature**: the section recipe (sketch contours, height) and
   the vertical-edge steps that change the section itself; replayed by the
   ring planner once, giving the base native body;
2. an ordered list of **native edits** (cap treatments today), each with
   its selection (design feature of the walls, cap side), its operation,
   and the ids of the parents it changed (its support, for diagnostics and
   for replacement checks).

Replay = base body, then each native edit applied to the native result of
the previous one (`section_patches::edit_cap`), without the planner.
Undo = drop the last edit. Replacing or removing edit `k` = replay from the
native state before `k` with the modified list; if a later edit no longer
applies, the whole transaction is refused and the stored history is left
byte-identical.

## Consequences

- A cap edit never re-plans the section: parents outside its support are
  byte-identical (embedded principles 1-2, contract §1).
- A vertical-edge step (section change) rebuilds the base body and replays
  the native edits on it; their supports are re-derived from the new base
  (they are geometric selections by design feature, not parent ids).
- Format: `section_history_v2` replaces `section_history_v1` (owner rule:
  no backward compatibility; bodies imported with `v1` must be rebuilt
  from their sketch).
- The operand check before an edit compares the STEP rebuilt by replay with
  the import, as today.
- Option B (store the current treated body next to the history) was
  rejected: the document grows with each edit and the stored body would
  duplicate what the history defines.
