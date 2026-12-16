# User parameters for native extrusions

## Edit a length in the operation tree

**Capability.** SolidCraft 0.63 with `forms@0.1`, plugin 0.6.25. **Historique**
lists dimensions from the verified native section history. A row is addressed
by the host feature, its native revision digest and the position in that
revision. Double-click or select **Modifier** to open a prefilled host form.
An outdated click re-reads the tree. An outdated submission fails.

| Recorded operation | Editable input in mm |
|---|---|
| Section extrusion | Height |
| Blind sketch loop or transverse profile | Depth |
| Circular cut added to the volume | Through radius, or blind depth and radius |
| Recorded edge or corner treatment | Fillet radius or both ordered chamfer setbacks |

For [three edges at a vertex](selective-stock-edges.md#three-original-edges-at-a-vertex),
the panel exposes each driving dimension even when a single command
assigned the same value to both end edges. **Z** identifies the
longitudinal step. The sign and sketch ID identify an end rail.
Rows can change order when the kernel groups profiles by size. After
each update the panel takes its row keys from the new revision.

When changing the size of a [selected end treatment](selective-stock-edges.md#two-round-sizes),
reapply its original sketch edges to the entire sequence on that end.
For instance, raising one radius from 0.25 to 1 mm moves its profile
after an adjacent 0.5 mm round. Later treatments on other openings
replay in their original order. If the combined history fails, the
previous revision and all recorded dimensions remain available.

The sketch, attachment, mode and edge identities stay fixed. A change of
height extends through loops and preserves the depth and starting cap of
blind loops. Values must be positive, representable on the host input
quantum and admissible to the original operator. Internal layers,
unsupported histories, stale or missing native references, changed host
presentations and failed downstream replay cannot be edited this way.
Keep the companion files with the document. For a body with published
expressions use the workflow below.

The candidate is rebuilt from the stored trivariate definition. All
geometric and map certificates remain those of the native operators.
Analysis admission requires its own check. The stored display is checked
against a fresh export. No surface reconstruction enters the design.
Only a successful replay and export can replace the display in one
timeline edit. Old revisions remain available for undo. The host browser
keeps its single feature per native body. The editable table is a docked
plugin panel. Use **Relire l’historique** after undo, redo or a tab change.

`tests/native_design_tree.rs` checks 52 seeded translated, rotated and
rescaled designs against fresh construction, plus invalid edits. Pocket,
profile, transverse and edge history tests cover attachment and replay.
After preparing an isolated workspace as in
[curved sketch rims](selective-stock-edges.md#curved-sketch-rims), run
`python3 scripts/headless_plugin/design_tree.py WORKSPACE target/release/solidcraft-trivariate`.
It creates a curved rim, changes height and radius, checks analytical
volume and native replay after reopening, and rejects stale, infeasible and
expression-linked edits.

On the three-treatment desktop plate the first radius changed from 0.5
to 0.4 mm and the later treatments replayed. A subsequent 0.4 × 0.3 mm
chamfer certified natively but failed display export with
`nonmanifold split boundary edge`. A 0.375 mm spline fillet after resizing
also hit the native integer limit. Both requests leave the displayed
revision unchanged. The editor never swaps setbacks or substitutes a radius.

## Publish named dimensions

**Capability.** SolidCraft 0.63, trivariate plugin 0.6.6, one native
extrusion with numeric height, no layered cuts and an optional sequence
of circular blind pockets and cap treatments. Supported dimensions are
height, pocket radius and depth and cap fillet radius. The host resolves
expressions, names and units. No changes to the native feature format.

## In SolidCraft

1. Finish the native operations, then choose **Publier les cotes** once.
   This adds named favorite lengths, leaving the geometry unchanged.
2. Open **Change Parameters**. For example, set the first pocket depth
   to `iga_hauteur / 4`. Existing user variables can be referenced here.
   The parameter comment binds the length to a native UUID, operation
   slot and target. Keep the comment intact when renaming a parameter.
3. Choose **Actualiser** to replay the definition and replace the verified
   import in one timeline edit. Save the document. Design notifications
   are read-only and cannot perform the edit automatically.

SolidCraft evaluates lengths in mm. Positive dimensions must be representable
on the native nanometre grid. Native validity and regularity checks are
unchanged. A failed replay does not install a new body. Fix the driving value
and refresh again. Missing, duplicate or stale links in a published set,
unsupported edits and incompatible units are refused. Publish after the
operation sequence is stable. Changing its structure can require removing
and republishing the user parameters. Keep the native companion files.

## In FieldCraft

Open the saved .sc with the [study launcher](fieldcraft-native-study-editor.md).
Favorite independent user lengths upstream of the linked inputs become
the study controls. A length depending on another parameter stays driven.
Unrelated favorites are excluded. Overrides use SolidCraft CLI on the study
snapshot. Native replay uses the resulting lengths, never the display mesh.
The original file remains untouched. Favorite status controls exposure,
not the SolidCraft link. Legacy files without bindings retain detached editing.

The sketch itself is not regenerated by this adapter. In particular a
parameter also used by a source sketch does not change the stored extrusion
outline. Do not use shared sketch variables for that purpose. Editing an
arbitrary constrained sketch, automatic feature regeneration on every
keystroke and live write-back from FieldCraft remain outside this capability.

## Checks

From a disposable workspace containing source.sc and companion/ for the
filleted pocket, run scripts/headless_plugin/build.sh WORKSPACE, then
python3 scripts/headless_plugin/parameters.py WORKSPACE. With the native
study tools built, run python3 scripts/check_solidcraft_dimensions.py
WORKSPACE/linked.sc for a seeded 50-variant sweep and a Rust solve.
