# No finite temporary tensor closure on a valid section

**Capability / adapter limitation, not a rejected design.** On `b3ad5a50`
the review drawing `mixed-n14` has 16 parents, 35 spans and a B report
(volume ceiling 49, angular ceiling 15). The drawing and a similarity
are in `tests/section_bridges/mixed.rs`. The same persisted body, before
adding mixed proposals, fails conforming STEP with `view parameter
overflow on parent patch7_layer0 axis 1`. The independent design-edge
view exports a valid solid. The two STEP requests are not interchangeable.

## Exact witness

Take local axis 1 of `patch2_layer0`. The endpoint of a partial interface
requires a cut at `7/16`. Read the tangent domains and flips of the four
native interfaces in order (indices from zero; omit `_layer0`):

| Interface | From → to | Parameter transport |
|---|---|---|
| 3 | 2 → 9 | `1 - t` |
| 16 | 9 → 10 | `t` |
| 13 | 10 → 8 | `t` |
| 4 | 8 → 2 | `7(1 - t)/16` |

Each input interval is `[0,1]`. The composite sends `t` to `7t/16`.
Every positive iterate of `7/16` is distinct and remains in range.
A conforming tensor partition propagating every cut across each parent
would therefore require infinitely many cells. Wider integer storage
would postpone, not solve, the refusal.

Do not merge nearby knots, increase tolerances, silently switch the
requested view, or repartition the saved body for this adapter. An
explicit finite-cycle diagnosis can improve the refusal. A finite
non-tensor export needs its own contract. This is not a reason to
weaken any map or treatment gate.
