# SolidCraft 0.52.0 direct-record identity probe

**Kind:** host integration probe. This is not a kernel design-B-rep or
semantic-identity qualification.

## Protocol

The probe starts from the R1.3 direct `ImportRecords` body: a 20 × 16 × 12 mm
box with a 6 × 6 mm blind pocket from z = 12 mm to z = 8 mm. H1 is an empty
sketch attached to the pocket floor using an exact face pick. H2 is a native
SolidCraft fillet, radius 0.5 mm, on the original pocket opening edge. A
record edit is applied through `timeline.edit`; each scenario has its own
fresh document. The output is saved and reopened before the same references
and body are inspected again.

Run with:

```sh
python3 tests/solidcraft_direct_records/r2_identity_probe.py
```

The runner uses the public `/usr/bin/solidcraft-cli` interface (or
`SOLIDCRAFT_CLI`) and writes transient scripts and `.sc` files under the
ignored `build/solidcraft-direct-records/r2-0.52.0/` directory. Its committed
observations are in
[`tests/solidcraft_direct_records/r2-identity-0.52.0.json`](../../tests/solidcraft_direct_records/r2-identity-0.52.0.json).
The 0.52.0 executable SHA-256 is recorded there. The probe does not modify a
user document.

The geometry variants are generated from the analytic fixture definition,
not from production builders:

| Variant | Record topology | Exact volume before H2 |
|---|---:|---:|
| R1.3 base | 11 faces, 24 edges, 16 vertices | 3696 mm³ |
| Pocket deepened from 4 to 6 mm | 11, 24, 16 | 3624 mm³ |
| Earlier second 4 × 4 × 4 mm pocket at x = 1…5 mm | 16, 36, 24 | 3632 mm³ |
| Original floor split into two coplanar record faces | 12, 27, 18 | 3696 mm³ |

The second-pocket record places its five wall/floor faces before those of the
original pocket; the original floor therefore moves from face record 10 to 15.
The floor-split record keeps the same material boundary and adds an internal
coplanar subdivision. SolidCraft's `model.faces` exposes both floor records;
its measurement kernel may merge coplanar faces in the displayed B-rep count.

## Results

| Scenario | H1 floor sketch | H2 opening fillet | After save/reopen |
|---|---|---|---|
| S1: deepen the pocket | Explicit error: `unknown immutable import face certificate no longer exists` | Recomputes on the unchanged opening edge | Same H1 error; H2 and body remain evaluable |
| S2: add an earlier pocket and shift the target floor record | Same explicit certificate error; no rebind to the newly indexed floor | Recomputes on the unchanged original opening edge | Same outcomes |
| S3: remove the earlier pocket from a two-pocket body | Explicit certificate error | Explicit error: `reference F1:face:1|F1:face:11 no longer exists as it was picked; reselect it` | Both errors persist; body is present without the failed fillet |
| S4: split the target floor into two coplanar faces | Explicit certificate error | Recomputes on the unchanged opening edge | Same outcomes |
| S5: permute face or edge record arrays with incidence remapped | Import warning: non-canonical face/edge order; H1 reports unknown body | The body becomes unavailable and H2 reports unknown body | The invalid import warning and missing body persist after reopen |
| S7: reverse only numeric `face_origin` values | Explicit certificate error despite identical geometry | Recomputes on the unchanged opening edge | Same outcomes |

S1, S2, S3, S4 and S7 produced no observed silent rebind of H1. The host
invalidates its exact imported-face certificate when the serialized import
payload changes. The certificate includes the imported record payload hash and
the host face name (for example `F1:face:10`). Save/reopen preserves the error
instead of guessing a replacement face.

H2 is not evidence of a semantic identity route. SolidCraft serializes the
fillet edge selector as the point `[7, 8, 12]` and stores a resolved face-pair
reference in feature history. The unchanged opening edge remains evaluable in
S1, S2, S4 and S7. In S3 its face pair disappears, and the host explicitly
asks for reselection rather than moving the fillet to another edge.

For S5 the `timeline.edit` command reported a recompute count, but the edited
import carried a warning (`faces out of canonical order` or `edges out of
canonical order`), `model.faces` found no body, and H1/H2 could not evaluate.
Saving and reopening retained the invalid import warning and missing body.
This is a failed host edit that leaves an invalid timeline state in the probe;
it is not an atomic refusal. A production plugin must preflight this record
ordering or restore the prior record set atomically. The host's canonical
record order also means arbitrary record-array permutation is not an available
identity mechanism.

H3 was probed with `select.set` for one stock face and one vertical pocket
edge. `selection.get` returned both. After save/reopen, the selection count was
zero. The SolidCraft 0.52.0 command registry exposes only `selection.get` and
`selection.delete` under the selection prefix; it has no saved selection-set
feature.

## Identity scope and limits

- R1's `face_origin` field is an array of numeric source-face indices. R1.1–
  R1.5 showed that permuting those values does not change host names such as
  `F1:face:<index>`; strings are rejected. Reversing the array on an existing
  H1 document still invalidates the import-face certificate. It is not a
  semantic identity field.
- No per-face or per-edge name/attribute field was qualified by the R1
  vocabulary probe. The host-generated `F<n>:face:<i>` and paired edge names
  are record/history handles, not kernel lineage.
- Tested face and edge array permutations are rejected by canonical-order
  validation. This does not establish how arbitrary canonical regeneration
  maps references.
- Only the rectangular blind pocket and listed topology edits were tested.
  There is no kernel-produced `DesignTopologyMap` in this probe, and no claim
  is made about general edits, plugin sidecars, or STEP label persistence.
- This report supplies evidence for the coordinator's D6 review; it does not
  decide D6.
