# P1: one L1 arrangement, real tensor costs

Capability diagnostics, no dispatch or claim. [Scope and reproduction](../../capabilities/section-refinement.md).
The P0 input list and library from `469c8daf` are the baseline. This is the
same exposed development set; the separate plate and offset witnesses are
not included in any of the 500 denominators. No changes to the archive.

| L1 diagnostic | Count |
|---|---:|
| Already within the volume limit | 410 |
| With a total span factor at most 4 | 479 |
| With a total span factor at most 16 | 487 |
| A / B / C (C is a warning) | 307 / 118 / 62 |
| Angle / cost / separation misses | 6 / 1 / 6 |

The 487 bodies have 13,339 resulting spans. Of the 77 actual refinements,
59 are B and 18 C, median span ratio 2. A 78th insertion is the separate
plate witness, 22 to 62 spans, B, angular ceiling 7, volume ceiling 37.
The offset witness is B with 13 spans and no insertion. The reference
counts for all 77 costs and common axial factors match the independent
V2 tensor data. No minimum is inferred for an alternative arrangement.

`cluster-49` needs 1,064 spans given its 43 initial spans. A single parent
would take 720. Refuse on cost, do not manufacture a C. `slit-28` uses the
last admissible ratio, 22 to 352, C; `skew-34` uses 23 to 52, B;
`skew-4` remains at 29 spans, A. These are controls, not rules. The 6
separation misses need P2, **not** a higher angular or storage limit.

The independent oracle compares the stored pre- and post-insertion nets,
not the refinement prescription. Check actual tensor restrictions in all
three axes; compare interface and design metadata and raw angular ceilings;
recheck the final volume bound. No mechanical acceptance, host edit, STEP
campaign or held-out qualification follows from this census.
