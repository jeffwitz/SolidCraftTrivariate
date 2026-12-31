# SolidCraft Trivariate Plugin

This is a separately installable SolidCraft command plugin. It snapshots the active
SolidCraft timeline for the native `solidcraft-trivariate` companion, displays a
companion-produced native sketch preview on explicit request, and inserts the companion's
STEP result through SolidCraft's own STEP importer.

## Desktop construction

The [preview and extent guide](../../docs/capabilities/desktop-previews.md)
covers the compact ribbon, preview limits, signed placements and two-distance chamfers.
For that ribbon, pass `--design-ribbon` to `scripts/package_solidcraft_plugin.py`.
The full development package also includes the diagnostic commands below.

## Native workflow (9 December 2026)

The current native section route owns the complete volumetric result in Rust.
SolidCraft provides sketch input, semantic selection, display and timeline.
Accepted edits publish a derived STEP and immutable native sidecar revision;
unsupported native operations refuse atomically. Main at `b187558` supports admitted extrusion, cap treatments, circular
through cuts and compact circular blind pockets with typed replay.
Isolated-stock GUI and headless acceptance and one connected headless
witness are qualified; general connected GUI remains open. See [current capabilities](../../docs/rtd/reference/current-capabilities.rst)
and [native feature history](../../docs/rtd/reference/native-feature-history.rst).

## Native Simulation workspace (SolidCraft 0.63.0)

The Linux kit supplies the Rust solver for the current native revision.
Install NumPy, SciPy and the Python VTK bindings for VTU field export, and
FieldCraft with its CLI for native post-processing. ParaView can also display the saved VTU. From inside the extracted kit:

```sh
./Lancer-SolidCraft.sh
```

Create a native feature and use **Simulation → Matériau, Encastrement,
Traction, Calculer**. Inspect **État du calcul**, then **Résultats** to
open the fields. Reopen saved documents with the same profile to retain
their immutable native sidecars. The packaged `SIMULATION.md` describes
optional engines and study outputs. The historical FieldCraft recipe and
bracket viewer documented below remain available separately.

## Install the desktop analysis kit

For the integrated workflow on Linux x86-64, download the
**solidcraft-fieldcraft-workstation-linux** artifact of the
[plugin workflow](https://github.com/jeffwitz/SolidCraftTrivariate/actions/workflows/solidcraft-trivariate-plugin.yml).
Extract the tarball and run this from the extracted directory:

```sh
python3 scripts/solidcraft_compact_desktop.py ./solidcraft-trivariate-0.6.19.zip
```

Keep the launcher running while SolidCraft is open. It prepares a separate
profile, seeds the reference bracket recipe and mechanical job, and discovers
the installed FieldCraft desktop and CLI. The Linux kit supplies the native
solver and the version-matched results writer. Run **FieldCraft IGA Bridge
Status**, then **Solve and Display IGA Field** from the plugin commands. The
operation solves the recipe named in the dialog. After a native-only CAD
edit, verify that your recipe represents the edited body before using its
mechanical result. The CAD-only ZIP can also be installed through Preferences.

[Desktop tutorial](https://jeffwitz.github.io/SolidCraftTrivariate/manual/tutorials/solidcraft-plugin.html) ·
[Analysis setup](https://jeffwitz.github.io/SolidCraftTrivariate/manual/how-to/solidcraft-fieldcraft.html) ·
[Fields and units](https://jeffwitz.github.io/SolidCraftTrivariate/manual/reference/fieldcraft-plugin.html)

## Commands

| Entry | Action |
| --- | --- |
| `fieldcraft-iga-status` | Read availability and the state of the latest analysis request. |
| `fieldcraft-iga-solve-display` | Queue snapshots of the selected recipe and job, run native elasticity, and open the sampled result in FieldCraft. |
| `snapshot-timeline` | Calls `timeline.export_script`, ignores the non-design Home view omission, refuses other omitted design content, writes `timeline.json` to the approved `companion` folder and attempts the checked volume construction. |
| `revolve` | Select a closed XY sketch (0 uses the latest), an X or Y axis direction, perpendicular offset in whole mm and an angle from 1 to 360 degrees. Produces a fixed native snapshot. Keep the profile on one side. For a solid shaft, place a straight edge on the axis with perpendicular ends. |
| `extrude-active-sketch` | Builds the selected pre-extrusion sketch as a new native-kernel body using `height_mm` (default 12, allowed 1–64 mm), audits it, and inserts its STEP payload as a native import feature. |
| `extrude-active-timeline` | Uses the existing sketch-plus-extrusion timeline importer. This is separate from sketch-only extrusion so it cannot duplicate an existing body by default. |
| `build-recipe` | Reads a JSON family recipe from the approved companion folder, builds and audits it with the shared Rust constructor, exports STEP, and inserts it as a native import feature. The `operation` dropdown defaults to `from_recipe`; it can override the tall box-cylinder suite with `union`, `intersection`, `a_minus_b`, or `b_minus_a`. For the qualified `fieldcraft_x64_y64` recipe, `rim` can be `sharp` (default), `chamfer`, or `fillet`. |
| `show-sketch-stage` | Reads `partition.json`, verifies the complete source script against the open document, adds the companion's ordinary sketch feature with `timeline.add`, and shows it with `browser.visibility`. |
| `hide-sketch-stage` | Rechecks the current timeline and preview feature, then hides that sketch with `browser.visibility`. |
| `insert-result` | Verifies the boundary of `result.step` against its embedded operand or matching companion recipe and adds it through SolidCraft's native timeline import feature, then sets the active viewport to native `shaded` style. |

There is no automatic preview creation or visibility change when installing, enabling, or
opening a design. Before the first explicit Show Sketch Stage action, the plugin has added
no preview feature. The preview descriptor is restricted to one plane and construction
line curves. SolidCraft renders and tessellates the native sketch and imported STEP with
its own renderer and kernel; this plugin creates no mesh, tessellation, or custom viewport
content. Inserting the result changes the active view style to shaded, a global display
setting; users can restore another style in SolidCraft's View menu.

For the audited `filleted_bracket_v1` native operand, the plugin now writes a grouped
host presentation for connected axis-aligned planar patches that inherit the same root
construction-face identity and exact plane. This lets SolidCraft present each eligible
end cap as one selectable face. A pick on an old ungrouped partition patch is resolved
against its exact shell perimeter and expands to the unique grouped design-face perimeter;
an edge pick on an internal seam within that group is refused. The exporter still keeps
the internal trivariate partition for construction and analysis. This path does not group
curved or oblique surfaces, does not establish persistent SolidCraft face handles across
topology edits, and does not claim semantic labels survive STEP import. Old open documents
keep their existing visual seams until a native treatment rewrites the imported feature.

The companion descriptor contract is `solidcraft_sketch_preview_v1`. It contains
`source_feature_id`, the exact `source_feature` and `source_script`, a `feature` sketch
with name `SCT Partition <source_feature_id>` and its assigned feature id, and optional
`internal_edges`. A preview installed by this plugin has its id recorded back into the
descriptor. Before every show or hide, the plugin verifies that the open timeline is the
recorded source timeline after removing only that exact preview `timeline.add` step. A
changed document or changed preview is refused. Companion files are read and written only
inside the folder the user approves as `companion` during installation.

The imported STEP text is carried in the native `timeline.add` feature, so host display and
tessellation use SolidCraft's reader and renderer without an external path or generated mesh.
`timeline.export_script` is SolidCraft's actual replayable command history. SolidCraft
0.48.1 refuses designs containing components or assemblies, and the plugin refuses any
export that omits design content. The host may list the Home view as omitted because it is
view state rather than a design feature; the plugin permits that item while refusing unknown
omissions. Visibility changes are saved with the design and
are undoable, per the host's `browser.visibility` contract.

## Build and check

Build a core Wasm module and wrap it as a component. SolidCraft does not link WASI
interfaces, so a `wasm32-wasip2` component is refused by the host:

```sh
rustup target add wasm32-unknown-unknown
cd plugins/solidcraft-trivariate
cargo build --locked --release --target wasm32-unknown-unknown
wasm-tools component new target/wasm32-unknown-unknown/release/solidcraft_trivariate_plugin.wasm -o solidcraft-trivariate.wasm
solidcraft-cli plugin check .
solidcraft-cli plugin test . --require-cases
```

`extrude-active-sketch` reads the specified sketch before any host extrusion and accepts
the native straight-segment profile subset supported by `solidcraft_polygon::extrude_source_sketch`.
`extrude-active-timeline` is the separate path for an already extruded sketch. The plugin
does not make a separate mesh; SolidCraft imports the STEP text as a native timeline
feature and renders the resulting body itself.

The component imports the `craft:plugin@0.2.0` `commands` and `files` interfaces from
SolidCraft's plugin contract. The workflow at
`.github/workflows/solidcraft-trivariate-plugin.yml` builds it, checks it with the
SolidCraft 0.63.0 CLI, tests the entries, and packages `plugin.json` with the component.

The plugin also exports SolidCraft 0.63.0’s UI provider. Its **Simulation**
workspace opens the standard French dialogs for material, boundary picks,
solver and results. See the [workspace contract](../../docs/capabilities/solidcraft-simulation-workspace.md).
The added wire declarations and license notice appear in
[the UI contract provenance](wit/SOLIDCRAFT-NOTICE.txt).

## Install in SolidCraft

1. Download `solidcraft-trivariate-0.6.19.zip` from the successful **SolidCraft Trivariate plugin** workflow artifact.
2. In SolidCraft, open **Preferences > Plugins > Install plugin…** and choose the ZIP.
3. Approve the `file` command group and choose a folder named `companion` with read/write access. The plugin reads recipes and writes `timeline.json`, `partition.json`, and `result.step` there.
4. Use the entries in the Model ribbon or Plugins menu. Place a recipe JSON in the approved folder and run **Build Recipe**. `operation` defaults to `from_recipe`; choose one of the four operations for the tall box-cylinder suite. `rim` defaults to `sharp` and also offers `chamfer` or `fillet` for the supported FieldCraft recipe. Incompatible operation overrides are refused before a feature is added.

## Upstream contract provenance

The minimal WIT contract in `wit/plugin.wit` is adapted from SolidCraft's
`crates/craft-plugin/wit/plugin.wit` and `docs/plugins.md` at upstream revision
`765f26e0d1fc7c66a0d03ea2dae28ee3b65270b8` (SolidCraft 0.48.1). Upstream is MIT/Apache-2.0
licensed. This plugin uses the documented WIT imports and host commands; it contains no
copied SolidCraft implementation code. Keep the upstream origin and revision with any
redistribution of the WIT-derived interface.

## Compact desktop ribbon

From the repository root, run:

```sh
python3 scripts/solidcraft_compact_desktop.py /path/to/solidcraft-trivariate-0.6.19.zip
```

The launcher installs the package in its own desktop profile and opens the sharp
bracket. Pass a second argument to open another design. The profile keeps Sketch visible from startup. Its
pinned sketch controls create a sketch, draw straight sides, rectangles and splines,
constrain them, and finish or cancel. SolidCraft retains its dropdown menus and
command search. The extrusion dialog accepts a single closed profile, including a periodic cubic spline.

Five modeling buttons occupy the plugin group. Extrusion reads an existing
sketch. Choose Add or Remove on a planar face and enter the depth. Admitted profiles on rectangular stock with a certified outer partition produce a full trivariate result; historical FieldCraft tool-only experiments used a host combination, not a qualified native-body edit. See [the face extrusion contract](../../docs/face-sketch-extrusion.md). Drill replaces a matching box with a centered through-bore. For a box
created by sketch extrusion, enter its source sketch ID and extrusion height.
Boolean edits the box and suppresses the selected cylinder. The qualified
Boolean operand pair is the tall box/cylinder example. Fillet and Chamfer require a complete native operand and replace its displayed
boundary after the kernel accepts the edit. Derived host bodies are refused.
For a Boolean operation, activate the tool field and pick the cylinder. Each operation uses SolidCraft's original viewport and undo history.

### Editing the matched bracket and returning to an earlier shape

The workstation kit opens the rational-boundary bracket document with its
matching initial trivariate model. The source model remains the sharp parent,
so new native edits begin from a reproducible baseline. To start a writable
session, run the following from the kit.

```sh
python3 scripts/open_matched_bracket.py solidcraft-trivariate-0.6.19.zip ./bracket-sessions
```

Each launch prints the path of the new document and gives it a private
companion directory. Select one segment
of a straight outside rail to treat its full length. The chain stops at the
perpendicular corner. Pick one segment of each rail to include that corner,
or select the curved inner return. Enter the fillet radius or chamfer
setback in millimetres. The Rust constructor builds and checks the geometry
before the plugin replaces the active import in one SolidCraft timeline edit.
Use **Edit → Undo** (Ctrl+Z) to return to the preceding shape and **Edit →
Redo** to restore the edit. A new edit from an earlier state starts a new
history branch.

The older bracket import carries its edited operand with the boundary. The
current typed section route instead references a checked immutable sidecar;
see the native history contract above. Reopening requires the corresponding
native record. For an original import built with an
older plugin, its matching source model must be available in the companion
directory. Bodies without a current trivariate operand are refused. The regression protocol lists the specific bracket selections
and dimensions used for qualification.
[Bracket history and size regression](../../tests/regressions/bracket_top_rails/history-protocol.md)

[Bracket edge treatment by axial knot insertion](../../docs/results/bracket-edge-knot-insertion.md)

### Review contacts and height steps

In **Volumes IGA**, **Include bounded contacts and height transitions**
is checked by default. The ordinary `snapshot-timeline` call with `{}`
retains the drawing history and uses this same plan. Explicit
`{"review_contacts":true}` requires companion success. Uncheck the
option for a strict snapshot.

A result with moved intersections includes `review.body.json`,
`review.step`, `review.contacts.txt` and `review.timeline.json`.
All four may have the suffix `.gz`. Use the filenames returned by this
invocation. The panel reports how many contacts moved. The reply gives
their local section axes and the largest squared motion bound in mm².
Read the [evidence and scope](../../docs/capabilities/solidcraft-column-timeline.md#explicit-review-of-displaced-intersections)
before reusing a result. An ordinary accepted placement with no
movement keeps the original file names.

In the compact French ribbon, **Inclure les contacts et les changements
de hauteur** is also checked by default. The other construction options
are absent from this profile.

A verified sketch tangency can guide the construction before the
ordinary partition. The same request can also recover an experimental
height transition after a layout refusal. Inspect `sketch_contacts`
for the two curve identities and whether the contact is exact.
A [bounded radius change](../../docs/capabilities/solidcraft-column-timeline.md#circular-support-at-a-rounded-interior-contact)
carries its own `radius_bound_mm` and appears in the panel. The
centre, line and both endpoints stay fixed. `profile_bound_mm` covers
the largest of the separate profile corrections. The endpoint count
can still be zero. Keep the whole `transition.*`
set for this candidate. Check the [change and vertex records](../../docs/capabilities/solidcraft-column-timeline.md#sharp-transitions-in-the-contact-review).
A successful export does not authorize mechanical use. Keep the saved
`.sc` for edits and for FieldCraft. The paired fork rebuilds the
same candidate by default and checks it against the saved design.

### Building volumes with terminal edge treatments

Save the design with its construction history. In **Model**, choose
**Volumes IGA** and grant the plugin a writable companion folder. The
plugin takes a snapshot, verifies the named edge witnesses, and builds
the [same terminal operations](../../docs/capabilities/finish-routing.md)
as the paired FieldCraft engine. On success it writes
`placed.body.json`, `placed.step` and the complete `placed.timeline.json`.
If one of these files would exceed SolidCraft's 1 MiB per-file limit,
all three names end in `.gz` instead. The panel shows that suffix.
Use the filenames returned by the command and a standard gzip reader.
Compare the decoded history with the current source before reuse.

The geometry panel reports parent count, construction role, map regularity,
any profile bound in mm, file format and the pending FieldCraft check.
A profile bound applies only to the fitted curves. The result panel
shows mechanical fields once a study is displayed. An edit clears both.
If the host interrupts an export, rerun the command before using any files.

An `edge_layers` view is for analysis only. The command leaves the active
CAD operand unchanged. FieldCraft validates the original design again
at solve time. Open the saved SolidCraft design there. STEP alone has no native history.

With an unsupported history the automatic command reports `host only`
and a reason. Do not use any placed file from an earlier request.
`snapshot-timeline` with `{"build_placed":true}` requests strict success.
Pass `{"build_placed":false}` for just the snapshot. See the
[history contract](../../docs/capabilities/solidcraft-column-timeline.md).

### Chamfering the floor of a circular blind pocket

In the design workspace select an arc where the cylindrical wall meets the
flat floor, then choose **Chanfrein**. One arc selects the complete circular
design edge. The distance in mm sets both setbacks, radially on the floor and
axially along the wall. It must fit inside the pocket radius and the remaining
untreated wall height. The opening and the floor belong to separate history
selections. After an accepted floor chamfer, selecting either of its circular
contact edges edits the same floor operation. Floor fillets are unsupported.

### Rounding or chamfering an outside corner that meets a pocket

From the sharp parent, select the straight outside edge. In **Fillet** the value
is the circle radius. In **Chamfer** the value is the distance measured back
along each of the two supporting faces. On a right-angle corner, a distance of
7 mm gives a 45° face joining the two 7 mm setbacks.

A pocket interaction outside the native construction is refused before editing.
The host-only side-opening fixtures are refusal regressions.

Open `tests/ribbon-bracket.sc` for the bore treatments, `tests/ribbon-box.sc` for
drilling, or `tests/ribbon-pair.sc` for Boolean combinations (features 1 and 2).
Reopen the original or use Undo when comparing alternative results.

### Driving a study from SolidCraft

In the [paired desktop](../../docs/capabilities/fieldcraft-handoff.md)
choose **FieldCraft** on the Model ribbon to open the first study. Edit
a dimension, send it again, inspect any stale sets and use Solve in the
same window. **Ouvrir une nouvelle étude** keeps the previous window
open and pairs the new study. The independent **Volumes IGA** button
builds the local volume companion without sending anything.

Use **Publier les cotes** once on a supported extrusion. Edit the resulting
favorites in **Change Parameters**, choose **Actualiser**, then save the
document before opening it in FieldCraft. See [supported dimensions and
expression replay](../../docs/capabilities/solidcraft-driving-dimensions.md).

### Replaying the 0.63 desktop regressions

Version 0.6.6 accepts the SolidCraft 0.63.0 history format `solidcraft/90`.
Optional requested extrusion names must match the resolved body names.
The workspace reads only the UI section of the manifest. On design changes
the listener replaces all six study fields with empty text through
`ui.set-data`. SolidCraft 0.63 forbids `ui.clear-data` in listeners.
No additional folder or command permissions are needed.

Use the full development manifest and a fresh staging directory containing
the component, icons and complete tests directory. From the repository root:

```bash
solidcraft-cli plugin test "$STAGE" --require-cases --json --out build/host-cases
python3 tests/references/solidcraft_spline_volume.py build/host-cases
```

The second check uses NumPy and SciPy. It reconstructs the periodic
chord-length fit independently. The unrounded spline gives 4685.321115617777
mm³. On the certified polynomial control grid (1/1024 mm), the volume is
1228232667/262144 mm³. Both end loops of the exported solid are integrated
using Green's formula. The host assertion uses the rounded geometry.

The dimension tests start from a 4 × 8 mm rectangle extruded 12 mm.
The first publishes its height. The second opens the linked design after
changing the expression to 15 mm and checks for 480 mm³ after refresh.
Keep the companion-dimensions files together with the designs.

The legacy STEP examples use outward-oriented outer bounds. Old files
whose STEP differs from their authenticated operand still require migration.
Do not bypass the DATA comparison. The conflicting-anchor negative case
keeps the previous host face-name mismatch. The other host-only cuts use
matching names and must still refuse for lack of a native operand.

### Fillet or chamfer a crossed spline opening (0.6.19)

Use a newly built tangent-aware transverse cut. Select one segment at
the entry wall and enable **Treat the entire contour**. Start with a
small radius or setback. The operation applies to the complete rim.
The entry cut can follow a through spline and precede a complete
stock perimeter treatment. The outer treatment is replayed on the
repartitioned stock. Existing older cuts require an explicit rebuild.
The computationally expensive demonstration uses a separately approved
desktop profile. Standard plugin limits may interrupt it.
See the [native contract](../../docs/capabilities/transverse-profile-cut.md#whole-lateral-opening-on-a-synchronized-sweep).
