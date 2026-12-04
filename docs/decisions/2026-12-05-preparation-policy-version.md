# Decision (proposed): versioned preparation policy in native operands

Kind: Capability format decision. Status: **proposed, awaiting owner
approval**. Date: 2026-12-05. Context:
[P3 fold allocation](../plans/2026-12-05-p3-fold-allocation.md).

## Problem

`embedded_nurbs_operand_v1` stores `source_model`, a `preparation` policy
object with four fixed ratio keys, the operation records and the current
body. Replay and audit re-run the preparation from the source with that
policy and require the identical body. Any change of the preparation
algorithm that alters an already successful preparation therefore makes
existing operands fail their audit, even though their stored geometry was
valid when written.

## Proposal

Add one optional key to the `preparation` object:

```json
"fold_allocation": "boundary_clearance_v1"
```

- Absent: the preparation rule in force at `4c37dd3` (current behaviour).
  Every operand written before the change keeps replaying byte-identically.
- Present: the named rule. New operands always write the key, with the
  newest rule.
- Unknown value: refused as `OperandNotNative` (no silent fallback).

The canonical-policy check of the reader accepts exactly these two shapes.
No other field, schema name or family changes. Further preparation changes
add new values of the same key.

## Consequences

- Old operands remain valid and auditable; new ones use the improved
  allocation.
- The preparation code must keep the old rule available for replay. Its
  cost is the code path kept alive, not data migration.
- Readers older than this change refuse new operands (unknown key), which
  is the intended forward behaviour.

## Requested from the owner

Approval of this optional key and of its semantics, or the choice of
another option of the P3 note (planner-side fix, or accept the limit).
