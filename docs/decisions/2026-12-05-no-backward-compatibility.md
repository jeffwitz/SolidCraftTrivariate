# Decision: no backward compatibility during development

Kind: owner decision. Status: **approved by the owner on 2026-12-05**.

## Decision

The project is in full development and single-user. Stored formats,
native operands (`embedded_nurbs_operand_v1`, `native_nurbs_body_v1`) and
operation histories carry **no backward-compatibility obligation**. An
algorithm or format change may make previously stored operands fail their
replay or audit. No version keys, legacy code paths or migration tools are
added for that purpose.

## Consequences

- A change that alters the preparation or a construction states in its
  commit that older stored operands no longer replay.
- Repository fixtures that depend on the changed behaviour are regenerated
  from their recipes in the same lot.
- The replay audit keeps its role for the current code: it still rejects
  altered or inconsistent operands.
- This supersedes the proposed versioned preparation policy (P3 note,
  option A, withdrawn).
