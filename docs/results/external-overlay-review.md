# Exact material replay · independent review, 25 December 2026

**Pass for the frozen draw.** The external reviewer reported 42 complete
solids out of 50 and zero false solids in one run of the
[frozen protocol](../plans/2026-12-25-external-overlay-review.md).
The gate required at least 40 and no false solid. No timeout or missing
output. Both directed material differences were reported as zero for
every accepted solid. This is a geometry result only.

| Group | Prior | Candidate |
|---|---:|---:|
| Separate or nested | 29/36 | 33/36 |
| Intersecting | 1/14 | 9/14 |
| All | 30/50 | 42/50 |

Eight refusals remain. Four were unresolved or tangent crossings. One
each involved insufficient true corners, integer overflow, a non-disk
face and a cost limit. This set is spent. The classes of the prior
refusals were known during development. Do not treat this as a fresh
blind estimate or extrapolate to laboratory parts.

## Provenance

- Ordinary exact mode at `16fd3a5e8e57a3c77e9b9af3302171701f5ea618`.
- Reviewer build with Rust 1.97.0, offline locked release.
  Executable SHA-256 `3a7b6a5936e0c7f7009a77468db33b0d3c6923edd9409972bc33d585fa422fb5`.
- Unchanged judge and reference builder. Only digest prefixes were
  provided, respectively `875aee97` and `564ad9d6`.
- Source report in `Revue_16fd3a5e8_pour_Astra.zip`, SHA-256
  `1cdbfef9ff2e0e0a6a09044eea1a539ae2e1f28eff440522c6b24ecd7245cf8d`.
  The reviewer retains the private inputs and per-case evidence.
  The development team did not rerun or reconstruct the draw.

## Exploratory evidence outside the gate

The reviewer ran a separate new draw with the same generator and oracle.

| Mode | Separate or nested | Intersecting | False solids |
|---|---:|---:|---:|
| Exact | 90/100 | 68/100 | 0 |
| Exact then bounded on refusals | 90/100 | 89/100 | 0 |
| Aligned | 2/100 | 67/100 | 0 |

All 21 extra bounded cases remain approximate. Largest reported bound
0.897 µm. A second remote bore broke all 21. Other public limitations
include two-corner cells and a bore beside a cut through a step.

An exploratory clock rewrite on the separate or nested group yielded
87/100 aligned outputs and zero internal weight mismatches on 7,839
regions. Spans rose from 11,079 to 11,779 on 86 common parts.
The reviewer compared volumes but did not repeat directed STEP differences
after rewriting clocks. This is not a pass for the original aligned mode.
A new private draw and laboratory histories are needed for further claims.
