# Capability · SolidCraft design handoff

The optional paired desktop takes a complete constructive history from the
active SolidCraft tab and opens a **new** study in the FieldCraft fork.
The button belongs to Model. Mesh controls, face sets, materials, steps
and results belong to FieldCraft. The SolidCraft selection, analysis
conditions and previous results are not synchronised. Repeat the command
after changing a dimension and define or verify the new study separately.

The guest needs only preview and timeline export commands and a write-only
companion folder. Preview writes nothing. The companion ignores stale
requests on startup, admits one launcher per profile, rejects incomplete
histories and reconstructs a command list containing only timeline.add
with box, cylinder, sketch, extrude, fillet and chamfer records. It copies feature data
unchanged. It never accepts a path or process name from the snapshot.
A replay error does not open a stale design. Keep the profile private.
Each successful request keeps the submitted timeline and an independent
part.sc in its own study folder. No upload or upstream integration.

FieldCraft rechecks the shape from the replayed design against native
analysis volumes. This transfer does not compare the original unsaved
SolidCraft boundary independently. A successful replay alone says nothing
about map regularity or analysis eligibility. The current native route
requires one supported vertical construction and identifiable host faces.
Imported geometry alone, other operations and unsupported traces cannot
obtain native status by transfer. No new tolerances, solver, file format
or change to design geometry. Retain the conventional FEM route.

## Edge finishing and stress studies

The companion passes complete edge selections, chain propagation, units and
dimension expressions through unchanged. SolidCraft resolves the features
on replay. The adapter applies no geometric tolerance and creates no
analysis blocks. An unresolved finish stops the handoff. A completed
round or bevel can be meshed with conventional FEM. The native column
route still excludes these histories. Never solve a pre-finish substitute.

The companion test covers 50 payloads per finish plus incomplete and
disallowed commands. A bottom fillet replayed through SolidCraft CLI
and checked by STEP import is the end-to-end example. A peak at the
end of a fixed face needs a separate mesh study even on a rounded part.
Keep the fixed set, loaded set and physical probe position explicit when
comparing methods. Moving a support defines a different load case.

## Build and use

Use SolidCraft and solidcraft-cli on PATH from the same installation.
Tested with 0.63.0. Use a new, empty private profile and the paired
FieldCraft fork at [hex-edge-grading](https://github.com/jeffwitz/fieldcraft/tree/87f1f47dd00d9abe1e5fe7013b8eefcc0cc0d81f).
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

Set FIELDCRAFT and DESIGN to the fork executable and a local SolidCraft
document. The profile helper verifies the plugin identity, approved hash
and command and folder permissions. Use the existing guest unmodified
for the original design ribbon. This separate package uses a smaller
guest and no custom workspace.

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
