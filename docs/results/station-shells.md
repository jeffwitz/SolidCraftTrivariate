# Claim: shell topology and material of station products

**80/80 new recipes and 12/12 separate controls passed** the two gates of
[the prospective audit](../plans/2026-12-22-station-shells.md) on
`a8c2871610fc846b2ad8b9f751c2f5bd86d9649b`. This is not a rescore:
[original L5](general-sweeps.md) still failed at 78/80. Its old reader,
missing controls and observations are unchanged. No production code change.

## What the two counts mean

A capped, injective sweep of a connected section with through holes has a
single shell: the end faces join the outer and inner walls. In a full turn
away from the axis, the two ends are identified. The outer wall is then a
shell and each of the *h* hole walls encloses a distinct sealed void.
The expected count is **1 + h**, still **one solid**. This rule assumes
simple disjoint loops, no mergers, and no contact except the prescribed
seam. It is not a rule for arbitrary STEP imports or a host policy.

On the two-hole control `double/3` (270°), OCCT read one positive shell.
On `double/4` (360°) it read an outer volume of 43,429.376843 mm³ and
inner volumes of −4,523.893421 and −1,421.223034 mm³. The net 37,484.260388
mm³ agrees with the source and native integration. Each cavity matched
exactly one hole by interior probes, not by shell order. In the new draw,
`revolution/{1,2,10,11}` each had two shells; all other draws had one.
Repeated indices across studies do not identify the same input.

## Results of the one invocation

| Group | Pass | +1 mm accepted | Atomic refusal | Native Gauss nodes | Material probes | Empty probes |
|---|---:|---:|---:|---:|---:|---:|
| Extrusion | 20/20 | 18 | 2 | 418176 | 436 | 475 |
| Revolution | 20/20 | 16 | 4 | 2453760 | 352 | 385 |
| Moderate loft | 20/20 | 20 | 0 | 608256 | 1336 | 1600 |
| Wide path | 20/20 | 14 | 6 | 7831296 | 1124 | 1227 |
| **New** | **80/80** | **68** | **12** | **11311488** | **3248** | **3687** |
| Known lofts | 10/10 | 10 | 0 | 63936 | 200 | 215 |
| Two-hole control | 2/2 | 0 | 2 | 1161216 | 86 | 100 |
| **Fixed** | **12/12** | **10** | **2** | **1225152** | **286** | **315** |

Every initial revision reopened identically. An accepted edit had to
change geometry, preserve the prescribed topology and ownership, and
reopen. An edit error counted only if the previous revision was unchanged.
The driver did not retain the reason for the edit error. The material and
shell checks apply to the **originals**, not the edited bodies. This is
not an 80/80 edit success claim.

The independent inverse checks every native integration point. Both the
source inverse and the independent STEP reader check the two-sided probes,
including cap exteriors, hole centres and voids. The reader also checks
signed shell volumes and solid moments. These finite numerical checks can
expose errors, not prove global injectivity. Development negative controls
on the full two-hole turn rejected a wrong count, a void labelled material,
two cavities sharing a tag and a missing tag (reader exits 6, 8, 11, 13).

## Evidence and limits

- [Raw rows and SHA-256 digests](station-shells/audit.tsv) · [original recipes and STEP](station-shells/evidence.zip)
  (replace `/` in the key with `-` and append `.recipe.json` or `.step`).
- [Per-key moments](station-shells/moments.txt): native `[V,cx,cy,cz]`,
  expected signed volumes and STEP `[V,cx,cy,cz,shells…,probe_count]` in
  mm³ and mm. Do not compare shell lists by index.
- Clean freeze, seed `0xa8c2871610fc846b`, 2026-12-22, Rust 1.99.1,
  GCC 13.3.0, OCCT 7.6.3. The exact build, invocation, independent methods
  and tolerances are in the protocol. No replacement, missing or inconclusive
  rows. Inspect the retained data; **do not repeat the reserved run**.
- Extrusions and revolutions reuse profiles. The new population is still
  rectangular stock, simple holes and quarter bends. The named lofts and
  two-hole controls are known inputs, not evidence of broader coverage.
  No conclusion on polygon transfer, timings, κ₂ or analysis admissibility.
