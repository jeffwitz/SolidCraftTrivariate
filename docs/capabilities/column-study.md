# Capability · SolidCraft design to a saved FieldCraft displacement

Engineering review only. Use the installed SolidCraft and FieldCraft CLIs
on PATH. Set SCT_FREECAD_PYTHON to the FreeCAD Python executable and
SCT_WIDE_COLUMNS to the wide_columns example built with the mixed outline
change. Build the optional column-elasticity tool with cargo build --release
--locked. In a fresh path for each revision run

```sh
column-elasticity --study part.sc revision-1 feature-1 feature-3 1 4
```

Insert --open immediately after --study to also open the saved result
in a new FieldCraft desktop process. The CLI waits for that process
to close. The default headless replay renders the same command sequence.

This example requests the underside of operation 1 and the full upper
cap group of operation 3. Units are MPa and mm. The user supplies both
identities each time. The command obtains the timeline and STEP from
the same saved design in SolidCraft. An unsaved desktop change is outside
this flow. Missing groups, displacement records, incomplete exports or a
changed source during the run refuse. No proximity-based replacement.

The independent external FreeCAD test oracle reads both STEP files.
It requires one valid solid on each side, volume agreement within
1e-4 mm³, optimal bounds and edge/vertex samples within 1e-5 mm, and
two directional cut volumes below 1e-7 mm³. These are replay checks on
the exported B-reps, not kernel tolerances or a geometric proof.
No solver call on a failed check. Retain the native regularity and
analysis restrictions of [column elasticity](column-elasticity.md).

The solver samples displacements at twice the horizontal knot resolution
and the actual axial subdivision. Linear hexahedra are display cells
only. Coincident samples on neighbouring cells are local to their
respective charts. No stress interpolation claim. The study invokes
FieldCraft to display the magnitude and embed the vectors in a new
result.fieldcraft. Only consume completed directories with complete.txt.
Errors can leave diagnostic files. The command does not overwrite prior
studies or install a desktop extension. Use --faces followed by the two
selectors and pressure, then --vtu fresh.vtu before the spacing, for
offline samples of one already checked body.

## Installed replay

Run python3 tests/installed.py /absolute/path/to/column-elasticity
/path/to/closed_arc_columns/cases fresh-output from tools/column-elasticity.
The script creates saved SolidCraft designs, issues timeline.edit, checks
pressure times analytic area and reopens the FieldCraft files with the
VTU moved aside. Peak values below are sampled display norms, not qualified
point extrema. Spacing 4 mm, pressure 1 MPa, the same IDs for both runs.

| Public history and edit | Compressive resultant N | Peak display norm mm |
|---|---:|---:|
| Counterbore diameter 10 to 12 | 54.78152 to 89.33904 | 1.83482e-5 to 2.05214e-5 |
| Flange boss diameter 36 to 40 | 703.71675 to 942.47780 | 1.22957e-4 to 1.24988e-4 |
| Rounded pocket length 40 to 42 | 1106.26548 to 1162.26548 | 1.47018e-5 to 1.48148e-5 |

The six host comparisons passed. A nonexistent pressure operation,
an existing destination and two different reference shapes refused.
The Rust test uses 50 seeded steps in two frames with exact display
cell and sample counts. The independent face study is a separate gate.
Do not infer qualification from a successful display.
