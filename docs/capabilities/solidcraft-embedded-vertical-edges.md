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
uses its live edge rows for application entry checks. The independent stock,
chamfer and fillet volume formulas, exact parent comparison, exact import
payload comparison and source-companion holdout are in the procedure. The
existing 50-case translated, axis-permuted and rescaled plate workflow also
checks semantic projection after three edge edits and a replacement. Real
viewport and ribbon observations are recorded separately from calls to the
desktop's plugin command.
