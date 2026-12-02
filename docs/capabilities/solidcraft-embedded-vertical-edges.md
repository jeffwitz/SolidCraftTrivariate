# SolidCraft embedded vertical edges

The first desktop adapter gate covers one visible extrusion-parallel crease
with canonical sketch lineage on a body backed by a single native STEP import
feature. The initial operation prepares its immutable source and calls the
public embedded-edge transaction. Later operations target the current sharp
crease or either vertical contact of an existing chamfer or fillet. The
current treatment is replaced using its original design-face pair and piece
index. All native geometry, interfaces, sizing and acceptance decisions come
from the [embedded-edge kernel contract](embedded-edge-treatments.md).

The host presentation uses the kernel's audited temporary shell. Adjacent
coplanar patches of one design face are grouped, including inner wires where
present. The display is recreated from the embedded operand, including the
current history, and compared to the STEP data persisted in the active import.
The grouping preserves edge references. A SolidCraft 0.52 import face handle
is scoped to the feature and identifies a face ordinal in that presentation
only. A pick must supply a live edge whose two face handles resolve in the
current exported face order. Both face incidences constrain the candidate;
endpoint and midpoint witnesses within the shared nanometre input quantization
verify it. STEP labels and host indices are transient. Persistent identifiers
are the original kernel face-pair key and piece index.

The adapter admits single-crease selections. Unresolved or ambiguous live
handles, mismatched witnesses, internal seams, unsupported face or group
picks on the embedded route, inadmissible requested sizes, and rejected
host edits preserve the preceding import. The native route performs a single
`timeline.edit` only after acceptance, STEP generation and bounded operand
encoding. Native source and edited documents use the installed plugin and
the existing STEP comment carrier. An external source companion can still
serve older imports when the source reproduces the stored geometry. Embedded
documents remain editable after reopening without that file. The legacy
treatment route for previously persisted Bézier edits retains its previous
parameters and regularity behavior.

Regularity is the geometric mode of the embedded kernel. Each accepted
candidate keeps the parent IDs and validates its stored maps per the kernel
contract. No SolidCraft solver qualification follows from the adapter.

The named desktop procedure is
`python3 scripts/check_solidcraft_embedded_edges.py PACKAGE.zip EMPTY_OUT_DIR`.
It runs the installed graphical host with an isolated plugin profile and
uses its live edge rows for application entry checks. It defaults to a
rectangular plate. The optional `--bore` variant stresses the through-bore
case. The independent stock,
chamfer and fillet volume formulas, exact parent comparison, exact import
payload comparison and source-companion holdout are in the procedure. The
existing 50-case translated, axis-permuted and rescaled plate workflow also
checks semantic projection after three edge edits and a replacement. Real
viewport and ribbon observations are recorded separately from calls to the
desktop's plugin command.

## Desktop qualification at 9744236

SolidCraft 0.52.0 qualified a 40 × 40 × 12 mm rectangular plate at the
default 30,000 ms guest ceiling. The sharp volume was 19,200 mm³. One 0.5 mm
chamfer measured 19,198.5 mm³; a second 0.5 mm fillet measured
19,197.856194490192 mm³. Replacing the first chamfer with a 0.75 mm fillet by
selecting its contact gave 19,197.907632093127 mm³. Save and reopen preserved
the exact import and native operand. Replacing that fillet at 100 mm produced
`SizeExceedsLocalLimit` with the exact previous feature and measured volume.
A valid 0.375 mm chamfer then gave 19,198.512444490192 mm³. Parent count
stayed five. These seven desktop states use `plugin.run` on live host edge rows.

A separate actual ribbon run clicked the sharp corner between lateral
`outer-0` and `outer-1` at piece 0, applied a 0.25 mm chamfer, and picked
its visible side contact to replace it with a 0.25 mm fillet. The persisted
operation key was identical. The volumes were 19,199.625 and
19,199.839048622547 mm³. Picking the central representation seam of an oblique
chamfer has no embedded-edge identity. Pick either of the two outer
contacts against the original walls. SolidCraft reports loop-orientation
repairs while opening these STEP imports.
