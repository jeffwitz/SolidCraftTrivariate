# Project status

**23 December 2026 · Capability · one section planner, not the default.**
Reduce redundant construction routes without changing the saved design,
weakening certificates or repartitioning for an analysis target.

## Active contracts

- [Fixed owner decisions D1–D10, U0 and U1](decisions/fixed-owner-decisions.md) remain binding.
  One native geometry per recipe revision; deform before repartitioning;
  keep design identities. Rust production only. No fallback around D8.
- Read [CAD to IGA](rtd/reference/cad-to-iga.rst), the [edge handoff](plans/2026-12-04-hard-problems-handoff.md)
  and the [embedded cap contract](plans/2026-12-06-embedded-cap-contract.md) for geometry work.
- [Validation gates](validation.md) · [active specifications](capabilities/) · [blockers](blockers/).

## Capability matrix

| Area | Available | Boundary / next proof |
|---|---|---|
| Material | [Regular sections](capabilities/regular-sections.md), [native parents](capabilities/native-nurbs-volumes.md) | No internal cut becomes a design wall. |
| P1–P3 | [Refine](capabilities/section-refinement.md) and [search](capabilities/section-search.md) using one closure | Opt-in only. Keep [corner supports](capabilities/planner-corner-supports.md); no held-out claim. |
| P4 | Locked height edits and experimental revision policy under review | Separate from #323. No stable file format, host undo or general moving holes yet. |
| P5–P6 | Curves, pockets and route retirement remain open | No removal before independent U0 coverage, host and mechanical gates. |
| Delivery | [Native body and feature decisions](decisions/fixed-owner-decisions.md) | Active STEP or replay changes require full T3. CAD validity is not solver admission. |

## Current work

- #323 (`ac82c7b8`): #309–318 including active STEP; require uncached T3 on the exact candidate.
- #319–322: separate review of locked replay, opening cuts, oblique range and revision policy.
- Validation: checked Rust first, T2 on PRs and a nine-group nightly matrix.
  Local driver tests are not a hosted T3. No default, acceptance threshold or scientific protocol change.
- Keep the 502 and 230 exposed inputs for development. Do not draw the reserved set.
  Open: 12 external misses at the search budget; retain D8 unless the owner explicitly decides otherwise.

[Previous status and evidence](archive/status-through-2026-12-23.md) are historical.
Keep this page short: replace the active line for a batch; put detailed evidence in the owning contract.
