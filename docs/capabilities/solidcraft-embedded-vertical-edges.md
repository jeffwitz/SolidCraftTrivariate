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
current exported face order. Both face incidences constrain the candidate and both endpoints must match
within the input quantum. A curved display edge can have a tessellated
midpoint at a different parameter than the native midpoint. In that case
the adapter checks both its distance to the candidate curve and its edge
length against the existing host tessellation envelope. The stored click,
when supplied, is verified on that same native curve. A tangent plane
reported for a blend face cannot establish whether a click lies on its edge. Ambiguity is refused. STEP labels and host indices are transient. Persistent identifiers
are the original kernel face-pair key and piece index.

On persistent-parent operands the adapter admits one semantic edge per native transaction. On the source
shell, selected segments must cover its complete classified chain. On an
embedded operand, selected contacts must resolve to the same face pair and
piece. Native
top-edge and vertical-edge requests use the selected chain directly. Unresolved or ambiguous live
handles, mismatched witnesses, internal seams, unsupported face or group
picks on the embedded route, inadmissible requested sizes, and rejected
host edits preserve the preceding import. The native route performs a single
`timeline.edit` only after acceptance, STEP generation and bounded operand
encoding. A successful treatment clears the host selection because replacing
the import may reassign every edge ordinal. Refusing an edit preserves the
selection. An edge shared by two distinct treatment surfaces without a
qualified construction is reported as an unsupported junction.
Native source and edited documents use the installed plugin and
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

## Edges of a SolidCraft Boolean result

The selected body must have a current complete trivariate operand.
A downstream host feature invalidates that ownership. The plugin refuses
before dispatch and restricts SolidCraft to exchanging verified native
boundaries, sketch input, display and document operations.

## Complete rectangular cap treatments on a block-complex import

On a sharp affine Cartesian box in the legacy block-complex format, selecting
the four verified import edges of one extrusion cap identifies its complete
perimeter. The plugin sends the semantic cap to `treat_edges` in one request.
A symmetric chamfer of setback `s` is admissible when `s` is below the depth
and twice `s` is below both transverse extents. At each height the band is a
rectangle with a linear inset on both axes, including its four mitres.
Both chamfer spans pass the strict Jacobian certificate. A fillet of radius
`s` has the same size limits and four cylindrical faces meeting at mitres.
Its rectangular sections have inset `s - sqrt(s² - z²)` at height `z`
from the wall contact toward the cap. The band Jacobian vanishes to first
order on the cap. Exact division by the axial boundary factor and positive
Bernstein coefficients certify regularity throughout the remaining span.
Each new face records its original design-edge chain and treatment operation. Retained
faces inherit their source lineage. Replay reconstructs the complete edit.
The legacy serializer stores the support and band as two Bézier spans.
This route does not change the prepared persistent-parent format.

The kernel regression `complete_rectangular_perimeter_is_one_replayable_chamfer`
checks material volume, exact replay, retained semantic edges and atomic
size refusal on upper and lower caps. The desktop regression also checks the round perimeter
against its analytic volume after save and reopen. An opposite cap is also
admitted when it belongs to a single affine rectangular support with four
exterior sides and all other cells behind its fixed back plane. Existing
bands remain in the complex with their original lineage. Incomplete groups
of distinct edges and caps spanning multiple patches remain outside this route.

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

## Through-bore stress and integrated packages

The final integration component at `df5997c043cce772cf971ec521952c9af3270674`
passed package inspection plus the rectangular native-feature sequence at
the default 30 s budget. An independent run completed in 19.40 seconds.
The separately packaged 120 s component completed the through-bore
sequence with 44 parents. The sharp volume was 18,257.52220392306 mm³.
After replacement and reopen, the volume was 18,255.42983601619 mm³.
After the final accepted chamfer it was 18,256.034648413257 mm³. The
100 mm refusal preserved the exact prior import. Relaunching the
treated .sc in its dedicated profile verified the persisted operand and
the host's 120,000 ms guest ceiling. The two delivered packages carry
the same component bytes. Their requested time budgets differ.

Use a staged folder that contains `plugin.json`, the built Wasm component
and its icons to reproduce the stress package and invoke the live host:

```sh
python3 scripts/package_solidcraft_plugin.py STAGE STRESS_DIST --guest-ms 120000
python3 scripts/check_solidcraft_embedded_edges.py     STRESS_DIST/solidcraft-trivariate-0.5.0.zip FRESH_OUT --bore --guest-ms 120000
```

The check configures the official host guest-time ceiling in a clean,
disposable profile and uses a separate CLI ceiling file when installing
the package. Both ceilings must accommodate the manifest request. The
standard package and its profile keep the default limits. The documented
default profile first refused the earlier through-bore attempt by guest
time and preserved the original feature.

See the [desktop receipt](../cad/embedded-edge-operations/solidcraft-desktop-rectangle.json)
for both workflows, package digests and actual pointer selections. The
L-profile document is verified up to Build Recipe and save. Its editable
source measured 4,000 mm³.

## Successive outer rim and through-cut operations

On audited rectangular stock, the ribbon can retain a previous cap round,
subtract an attached, admitted through-profile, and edit the disjoint opposite
outer perimeter. The native history records the authored order. Rebuilding
the stock treatment and the cut in the equivalent geometric order requires
certified clearance of the complete profile in every layer. The persistent
sketch remains attached to its original import. The result uses the audited
block-complex compatibility path.

Select the exterior edges along the complete opposite rim. The plugin
identifies the cap and four stock wall identities from the incident faces
and verifies the edge witnesses. The curved lip of the hole is a separate
design edge. The native blend on that lip remains open. The dedicated desktop regression accepts a copy of the already cut reference
plate and checks the chronological history and independent volume after reopen:

```sh
python3 scripts/check_solidcraft_embedded_edges.py PACKAGE.zip EMPTY_OUT --continue-perforated-plate PLATE.sc
```

Every accepted chamfer, fillet and extrusion in the desktop edge workflow
must be undone in one step and redone in one step before reopening a file.
Compare the complete exported feature commands (including the native operand)
and the measured solid volume with the two recorded states. When delivering
an interactive undo example, open the preceding geometry and apply the final
edit in the visible session; opening a file with the edit already saved
does not put that edit on the session's undo stack.

### Whole cap contour from a single edge

The desktop fillet and chamfer commands expose an opt-in whole-contour
selection for native section histories. One or more verified horizontal
edges must resolve to the same sketch contour and the same cap side. With
the option disabled all sketch entities on that contour must be selected.
The native constructor still decides whether it can treat the full contour.
An interior split between two connected presentation faces with identical
design identity and identical certified oriented axis-plane normals is
reported as a partition seam. Unknown curved edges retain the usual
selection refusal. The option adds no native history or geometry format.
