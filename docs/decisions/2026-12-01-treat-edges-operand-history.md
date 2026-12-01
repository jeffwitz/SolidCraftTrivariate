# Persist native edge treatments as replayable operand operations

**Status:** Approved by the owner on 2026-12-01 (pre-authorized in the night specification).

## Decision

An accepted edge treatment is represented in the existing
`audited_treated_block_complex_v1` model and `audited_native_operand_v1`
`solidcraft_operand` history. Each new operation record uses:

- `engine: "treat_edges_v1"`;
- `selection_space: "current"`;
- a semantic design selection and explicit tangent-chain flag;
- the operation kind and exact rational size pair(s);
- the effective approximation tolerance and any explicit override;
- the requested regularity mode.

History replay decodes that record into the frozen `EdgeTreatmentRequest`,
calls the same geometry constructor used by the public operator on the current
replayed model, then compares the result with the stored geometry. The
constructor does not call the public transaction wrapper, so replay cannot
recursively append history. The kernel publishes a candidate only after this
round trip and its geometric audit succeed.

The first admitted operation does not require a schema or family change. If
the input has no existing operand history, its audited model becomes the
history root. Existing operation records remain in order and the new record is
appended. On refusal, the exact original model remains the outcome's
`previous_model`.

## Rationale

The record is an operation, not a snapshot of modified controls. Recomputing
from the root preserves the source of truth and makes save/reopen, auditing
and undo/redo deterministic. Keeping the geometry and history in the already
used operand format avoids introducing a second persistence family.

## Consequences

- The accepted candidate must reproduce byte-for-byte as JSON geometry when
  its operation history is replayed.
- Operation sizes remain rational at the kernel boundary.
- Unsupported requests and failed replay are typed refusals to the caller;
  they do not trigger a host-side fallback.
- The operation schema does not claim support for multiple selected chains;
  junctions, chains and additional edge classes remain independently gated.
