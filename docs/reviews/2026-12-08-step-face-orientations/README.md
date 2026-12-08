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

## Recommendation

The four-level diagnosis localizes the repair to the kernel STEP writer.
The native NURBS body remains unchanged, the direct D10 STEP no longer needs
SolidCraft orientation repairs, and Open CASCADE confirms a valid closed
solid. Review this focused candidate before merging it; keep the SolidCraft
import behavior and the NURBS geometry untouched.
