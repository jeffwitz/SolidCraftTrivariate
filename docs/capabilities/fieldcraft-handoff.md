# Capability · SolidCraft design handoff

Use **FieldCraft** in Model to send the active SolidCraft history to
the paired desktop. The first transfer opens a new study. Subsequent
transfers update that same window through the normal `geometry.open`
path with its default keep policy. Review any stale faces before solving.
Changing the geometry invalidates the previous result. Select **Ouvrir
une nouvelle étude** to open a separate window without editing the
previous study. The last window created by the launcher owns the link.
Closing it never redirects an edit to an older study. Restarting the
launcher starts a fresh pairing. Geometry, IGA controls, face sets,
materials, steps and results live in FieldCraft. Selecting an edge in
SolidCraft does not select a mechanical boundary condition.

The separate **Volumes IGA** panel describes the reconstructed companion.
It does not control transfer or supply loads. A geometry edit clears its
summary. Use the paired **FieldCraft** action after the edit so the engine
can rebuild and verify the new solid before solving.

The handoff guest needs only preview and timeline export commands and a write-only
companion folder. Preview writes nothing. The companion ignores stale
requests on startup, admits one launcher per profile, rejects incomplete
histories and reconstructs a command list containing only timeline.add
with box, cylinder, sketch, extrude, fillet and chamfer records. It copies feature data
unchanged. It never accepts a path or process name from the snapshot.
A replay error does not open a stale design. Keep the profile private.
Each successful request keeps the submitted timeline and an independent
part.sc in its own study folder. A separate request for a new study uses
a second fixed filename. Updates go to the last paired child on inherited
standard input. Only the name of a generated study directory is accepted.
Resolve its fixed part.sc within the original canonical profile and reject
symlinks, missing files and arbitrary commands. The receiving window
checks the design path and document revision before each update and
waits for the active job or prompt. Replacing the document breaks the
link. No control port, upload or upstream integration is required.

FieldCraft rechecks the shape from the replayed design against native
analysis volumes. This transfer does not compare the original unsaved
SolidCraft boundary independently. A successful replay alone says nothing
about map regularity or analysis eligibility. The current native route
requires a supported construction and identifiable host faces, including
qualified mixed-axis sweeps and terminal edge selections.
Imported geometry alone, other operations and unsupported traces cannot
obtain native status by transfer. No new tolerances, solver, file format
or change to design geometry. Retain the conventional FEM route.

## Edge finishing and stress studies

The companion passes complete edge selections, chain propagation, units and
dimension expressions through unchanged. SolidCraft resolves the features
on replay. The adapter applies no geometric tolerance and creates no
analysis blocks. An unresolved finish stops the handoff. A completed
round or bevel can be meshed with conventional FEM. The paired IGA engine applies
[finish routing](finish-routing.md) to the complete design by default.
An unsupported operation must never solve a pre-finish substitute.

The companion test covers 50 payloads per finish plus incomplete and
disallowed commands. A bottom fillet replayed through SolidCraft CLI
and checked by STEP import is the end-to-end example. A peak at the
end of a fixed face needs a separate mesh study even on a rounded part.
Keep the fixed set, loaded set and physical probe position explicit when
comparing methods. Moving a support defines a different load case.

## Build and use

Use SolidCraft and solidcraft-cli on PATH from the same installation.
Tested with 0.63.0. Use a new, empty private profile and the paired
[FieldCraft fork](https://github.com/jeffwitz/fieldcraft/pull/6) with
`--solidcraft-session` support.
Its scripts/build-iga.sh pins the analysis dependency separately.

```sh
set -eu
dst=$(mktemp -d)
export CARGO_TARGET_DIR="$dst/target"
plug=plugins/solidcraft-trivariate
cargo build --manifest-path "$plug/fieldcraft/Cargo.toml" --locked --release --target wasm32-unknown-unknown
cargo build --manifest-path tools/solidcraft-fieldcraft/Cargo.toml --locked --release
mkdir "$dst/stage"
cp -R "$plug/icons" "$plug/plugin.json" "$dst/stage/"
wasm-tools component new "$dst/target/wasm32-unknown-unknown/release/solidcraft_fieldcraft_guest.wasm" -o "$dst/stage/solidcraft-fieldcraft.wasm"
python3 scripts/package_solidcraft_plugin.py "$dst/stage" "$dst/kit" --fieldcraft-handoff
python3 scripts/prepare_design_ribbon.py "$dst"/kit/solidcraft-fieldcraft-*.zip "$dst/profile" "$dst/profile/companion" --fieldcraft-handoff
"$dst/target/release/solidcraft-fieldcraft" "$dst/profile" "$FIELDCRAFT" "$DESIGN"
```

Set FIELDCRAFT to the paired fork executable and DESIGN to a local
SolidCraft document. Omit the final argument when starting without a
design. For both buttons on the standard Model ribbon, replace the
profile preparation command above with the following command. VOLUMES
is a package built with `--design-ribbon`.

```sh
python3 scripts/prepare_design_ribbon.py "$VOLUMES" "$dst/profile" "$dst/profile/geometry" --with-fieldcraft "$dst"/kit/solidcraft-fieldcraft-*.zip
```

The two guests have separate folder grants. **Volumes IGA** can read
and write its own geometry folder. This action never submits an edit to
the paired window. **FieldCraft** has write-only access to the private
handoff folder. The profile helper verifies both identities and package
hashes, the command permissions and the folder grants. The launcher
must be started from that same profile for transfer to work.

## Checks

Run `cargo test --locked --manifest-path tools/solidcraft-fieldcraft/Cargo.toml`.
Check 50 generated translated, axis-permuted and scaled feature payloads
for exact transfer and reject omissions, imports and non-feature commands.
The desktop smoke check under Xvfb executed the button's command on an open
slot, assigned a restraint and pressure on geometry in FieldCraft, ran
Mesh → Trivariate Hex20 with both edge kinds, then Solve. The 4,812 elements
include 20 below 0.2 scaled Jacobian. The model reopened with current
results. This is a workflow check. It does not qualify corner stresses,
arbitrary histories or silent reuse of loads across edits.

## Planar faces continued across tool boundaries

A planar B-rep face can cover pieces from successive operations even
when it retains just one feature name. A direct operation match remains
the first choice. On a partial match with missing area, use
`TensorBody::planar_boundary_links` to obtain candidate continuations.
This is an incidence query on the unchanged body, including exact
T junctions. It does not merge volumes, host selections or design names.

* Use the sewn boundary before presentation grouping. Two regions need a
  common edge of positive length. Point contact and disconnected but
  coplanar faces supply no link. All weights must be positive. Establish
  the outward direction from a regular clamped corner and test every
  control against its plane in rational arithmetic. A common edge and
  parallel outward normals then give the same oriented carrier. A
  singular corner may be skipped. No regular corner means no proposal.
* Start with nonempty coverage of a named operation. Keep its explicit
  design role at every step. A donor must have a declared operation
  and its witnesses must lie inside the selected projected trim, with
  the original normal and chord checks. Stop at an unverified donor.
  Recheck the union against the selected face area, vector area and
  first moment. A second tag cannot claim the same analysis region.
* The ordinary solver tests and regularity restrictions are unchanged.
  Failure to recover the entire selection is an error. No nearest-face
  or whole-support substitution is allowed.

The kernel generator splits random sides of a brick into four regions,
then checks the four side contacts and both absent diagonals under 52
rational rotations, axis permutations, translations and changes of scale.
An omitted window and a twisted carrier are negative controls. The paired
host regression selects a wall and floor shared by two cutters, applies
distinct pressures on those faces and the opposing return, then moves
the restraint onto the entire shared wall.

The partner also checks analytic normal directions on the selected
planes and curved supports before testing the integral cover. A small
region near an edge cannot belong to both the end and wall of a tool
merely because it fits the display chord envelope.

### Choosing a local grid in the paired host

For a pressure, traction or distributed force, **Native volumes · loaded face edges**
uses [two levels on the boundary of the loaded region](parent-spline-analysis.md#refinement-at-the-boundary-of-surface-loads).
The setting `native_loads` belongs to the calculation step. The design
is unchanged. Reopen this setting with a build of the fork that offers
it. A support-only concentration or a smaller uniform spacing may be
more effective when most faces are loaded.
