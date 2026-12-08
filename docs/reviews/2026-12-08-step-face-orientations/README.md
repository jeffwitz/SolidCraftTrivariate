# STEP face-bound orientation diagnosis

## Scope and revisions

This review isolates the 22 face-orientation repairs reported by SolidCraft
when it imported the native D10 STEP. The STEP sewing integration is already
on `main` at `6946719ad014431ed5b10a96063de84a766e555f`. This candidate is a
separate change on `luna/step-face-orientations`; it does not modify the
NURBS parent maps, controls, knots, interfaces or partition.

## Finding

The warning reproduces on a single `reference_rectangle_v1` box: the original
kernel STEP import reports three repaired faces. The D10 direct kernel STEP
reports 22. This rules out the D10 cut and the rational-edge sewing repair as
the source of the orientation mismatch.

There are two independent STEP orientation fields:

- `FACE_BOUND.orientation` says whether the loop keeps its original sense when
  used as a face bound; false reverses each component oriented edge.
- `ADVANCED_FACE.same_sense` says whether the geometric surface normal agrees
  with the topological face normal.

These definitions are in [ISO 10303-42:2003, clauses 5.4.16--5.4.17 and
5.4.20](https://quaoar.su/files/standards/Standard%20-%202003%20-%20ISO%2010303-42.pdf#page=219).
`split_raw_faces` already constructs and orients each boundary loop. The
writer then incorrectly copied `same_sense` to the outer `FACE_BOUND` flag,
applying the reversal a second time on faces with `same_sense = false`.

The writer now emits the primary loop as `FACE_OUTER_BOUND(...,.T.)`, leaves
inner loops as `FACE_BOUND(...,.T.)`, and preserves `ADVANCED_FACE.same_sense`
as computed from the native face. This is a boundary serialization change
only.

## Four orientation levels

| Level | Evidence | Result |
| --- | --- | --- |
| Native volume | `audit-native-feature` reproduced the body definition; D10 regression compares the body before and after each export | unchanged; body digest `sha256:62aaa5e02cc5ae073559ea3a32cdd1525d1a3a0c57d811aa184cb8ec338de46b` |
| Derived boundary | `split_raw_faces` reverses the ring and its curves as required by the face sense before serialization | ring directions and surface geometry unchanged by this patch |
| STEP entities | Comparison of old and new direct D10 data, excluding the `FILE_NAME` timestamp | exactly 39 primary bound entities change from `FACE_BOUND` to `FACE_OUTER_BOUND`; 22 old `.F.` flags become `.T.`; six inner bounds are unchanged; all 39 `ADVANCED_FACE` entities are byte-identical (17 `.T.`, 22 `.F.`) |
| SolidCraft import | Headless `document.inspect` on the original and candidate exports | original direct D10: 22 repairs; original box: 3 repairs; candidate direct D10 and box: no orientation repair warning |

The pre-existing SolidCraft `file.export` output was also compared. Its
re-import has no repair warning. The newly imported candidate re-export has
39 `FACE_OUTER_BOUND` flags set to `.T.`, six inner `FACE_BOUND` flags set to
`.T.`, and 39 `ADVANCED_FACE` entities. Its `same_sense` distribution differs
by one face from the native STEP because SolidCraft writes a distinct AP242
representation. Therefore the host export is a separate representation, not
a byte-for-byte reference for the kernel writer.

## Independent geometry checks

Open CASCADE read the native STEP directly and the SolidCraft re-export. Both
produce one valid, closed solid with one shell:

| File | Volume (mm³) |
| --- | ---: |
| Native D10 STEP after orientation fix | 6953.235267258311 |
| SolidCraft AP242 re-export of the fixed import | 6953.235278044958 |
| Simple box STEP after orientation fix | 3200.000000000001 |

The D10 direct-vs-re-export relative volume difference is `1.55131342e-9`.
The repo-tracked external oracle is
`tests/references/step_face_orientation_oracle.FCMacro`. For example:

```sh
SCT_STEP_ORACLE_INPUT=/path/to/native.step \
SCT_STEP_ORACLE_REPORT=/tmp/native-step-audit.json \
freecadcmd -c tests/references/step_face_orientation_oracle.FCMacro
```

The native sidecar audit reported `definition_reproduces_body=true` and three
edits (cap treatment, D10 cut, cap treatment). The exact regression test also
checks byte-for-byte body equality around STEP export.

Artifact hashes for this comparison:

| Artifact | SHA-256 |
| --- | --- |
| Original direct D10 STEP | `46062a5b58d143f15dcd96b3495fe49d237aa3f6ce6fe3a38e1722f49f3afa5a` |
| Original SolidCraft D10 re-export | `cdb14eb53feb883986ac3580117ccf700ae2411d8e0c735d2a5e6fae937db8c0` |
| Candidate direct D10 STEP | `dd1eb5bce984437299dc80f7eae96b705b3d233b5c2cada212043f82146955cd` |
| Candidate SolidCraft re-export | `22091f0c6e6717d28b8f0299e1d378a04f4e06b01db2887d748a31c3a344d590` |
| Candidate direct box STEP | `b7e7d67c12ab5e26f3abc217ec939cc6566d5339498531c43fbe87a3f6528fb1` |
| Native sidecar revision | `bb9ba27654397e6dbec9c247b0da089f9966b5655f1ae98023b03b34ffcb025b` |

## Validation run

- `cargo fmt --all -- --check` and `git diff --check` — both passed.
- `cargo test --profile iter --locked --offline --test boundary_shell` — 3/3
  passed in 0.06 s of test execution.
- `cargo test --profile iter --locked --offline --test s4_cut_fallback rebuilt_hole_chamfer_exports_a_closed_split_edge_step -- --exact` —
  1/1 passed; the D10 cut and chamfer exports both satisfy the STEP-bound
  assertions and leave the body unchanged; 5.28 s test time.
- `cargo test --profile iter --locked --offline --test s4_cut_fallback` —
  4 passed, one existing full campaign ignored; elapsed test time 91.62 s.
- `solidcraft-cli run ... document.inspect` — original direct box and D10
  reproduce the 3 and 22 repair warnings; the fixed direct box and D10 and
  the SolidCraft re-export import without repair warnings.
- `freecadcmd -c tests/references/step_face_orientation_oracle.FCMacro` —
  candidate D10 direct STEP and SolidCraft re-export are valid, closed, and
  each contain one solid.

`make check`, the full S4 corpus, GUI acceptance and `make check-full` were not
run. The source recipes under `docs/site/data` were not rebuilt. All published
STEP outputs produced by this shared writer will change; regenerate and audit
them only after review of this candidate.

## Qualification update — 2026-12-08

The candidate was qualified further without changing production geometry.

### Closed-cavity orientation

The active `rectangle_internal_rectangle` recipe was rebuilt with the candidate
CLI. Its audited model JSON is byte-for-byte identical to the published model;
the recipe still produces 14 blocks and one cavity. The committed oracle
`tests/references/step_cavity_orientation_oracle.FCMacro` imports both the old
published STEP and the candidate STEP directly through FreeCAD/OCCT. Each has
one valid solid and two closed nested shells (22 exterior faces and 6 cavity
faces). For all 28 faces, probes on either side of the midpoint normal confirm
that the topological normal points out of material, including into the cavity.
The candidate volume is `9918.079999999998 mm^3`, equal to the old STEP
readback. This tests the closed-shell path, not only the STEP attributes.

The box/cylinder STEP was also regenerated and read directly by FreeCAD/OCCT:
one valid closed solid, one shell, 16 faces, volume
`18257.522204859837 mm^3`, and 960 independent material classifications
matched. Its analytic/adaptive volume is `18257.52220392306 mm^3`.

### Published outputs

The 67 active gallery STEP assets were rebuilt from their existing recipes.
For every entry, the native model JSON and model audit remained identical;
only the STEP digest in the audit and the manifest download hashes changed.
The historical `bench_poly_seeded_convex_20` publication was left untouched.
The STEP files in the active G2, S3, fixed-rim and FieldCraft compact-bundle
deliverables were rebuilt from their existing recipes or models. The independent
SolidCore G2 STEP and all non-STEP members of the FieldCraft archive remain
byte-identical.

`make check-published-geometry` passed in 3m08.614s. This includes 67 fresh
gallery builds/audits/exports, the historical publication record, 38 reference
geometry checks and 243 recipe replays. The independent gallery readback ran
through FreeCAD 26.3/OCCT using `check_gallery_geometry.py --read-step`: all 68
published solids (67 active plus the one historical publication) were valid and
closed; elapsed time was 1m36.255s. `git diff --check` and
`cargo fmt --all -- --check` also passed.

The focused regressions passed: `cap_face_export` 2/2 and
`step_rational_straight` 8/8. `CHECK_PLUGIN=1 make check-integration` passed on
the candidate before publication refresh; its plugin Rust suite reported 47
passed and one ignored.

### Recompiled plugin acceptance

A fresh WASM package was built from candidate source with the pinned
`wasm-tools 1.262.0`; its WASM SHA-256 is
`796da101a6f310eb44d22cd7685d08d56c09813d775a86b6c6d675e89bafd743`, and the
ZIP SHA-256 is
`38752eefe94c3e2c3b56f811f3bbdbe134c0909f4bb78ea21d46f478b461453b`.
`scripts/headless_plugin/s4_step_acceptance.sh` passed with the shipped limits:
the D10 cut, follow-on chamfer, atomic near-miss refusal, replacement of the
first fillet, Undo/Redo, native audits, STEP export, SolidCraft readback and
independent OCCT readback all passed. The final body has 12 native parents and
volume `6953.235296 mm^3`; the STEP import is one valid closed solid with volume
`6953.235278044958 mm^3`, inside the existing relative `1e-6` envelope. The
through-cut host command was initially reported as 1408.3 seconds in this run;
the serializer change did not alter the parent geometry or the operation.
**Correction (2026-12-08):** that elapsed value is invalid. The successful
command ran under a 120-second external timeout, while the old harness measured
with `time.time()`. Controlled monotonic A/B runs took 20.3 seconds median on
baseline `6946719` and 20.2 seconds on candidate `4b18dac`; the saved evidence
does not establish whether the old value came from a wall-clock discontinuity
or a log association error. See
[`docs/results/2026-12-08-d10-runtime-diagnostic.md`](../../results/2026-12-08-d10-runtime-diagnostic.md).

The generic `solidcraft-cli plugin test` run is not green: with
`--require-cases`, 3 cases passed and 11 default-entry cases failed because
they lack sketch/body inputs or an active FieldCraft desktop bridge; without
`--require-cases`, 3 passed, 9 failed and 2 were skipped. The targeted D10
acceptance above did pass. No baseline comparison was made for these unrelated
default-entry cases.

The requested graphical D10 reception was not completed. The available
SolidCraft bridge remained headless, and the interactive desktop was already
in use; no GUI result is claimed. On 2026-12-08, the owner explicitly waived
this gate for the STEP serialization change and authorized fast-forward
integration from the reviewed `main` base. Graphical reception is deferred to
the next functional milestone; this waiver does not claim a GUI result.

## Recommendation

The four-level diagnosis localizes the repair to the kernel STEP writer. The
native NURBS body remains unchanged, the direct D10 STEP no longer needs
SolidCraft orientation repairs, and Open CASCADE confirms valid closed solids
for the D10, box and cavity cases. The owner accepted the qualification and
explicitly waived the graphical gate for this serialization-only change; the
candidate is authorized for fast-forward integration. The STEP work is closed
unless a new exporter defect is demonstrated.
