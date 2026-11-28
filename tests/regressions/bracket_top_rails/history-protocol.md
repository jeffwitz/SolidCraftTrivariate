# Bracket edge history and size regression protocol

Baseline 3cc9ae2. Use the unchanged 36-volume matched bracket and SolidCraft
0.48.1. Work on disposable documents. A successful request must use the Rust
operator and pass the existing STEP material and volume oracle at its actual
size. Test both a 0.1 mm inner return and the adjoining 7 mm outer rails for
chamfer and fillet. Preserve the 0.25 mm cases. A failure at either requested
size remains a coverage failure. A treatment deeper than the qualified layer
must refuse atomically.

Start from the original document, apply two compatible native selections, and
check each resulting solid. Undo once and compare against the first solid.
Undo again and compare against the original. Redo both steps and compare again.
From an undone state, branch with a different edit. Exercise an invalid size
and check the geometry and editable operand are preserved. Reopen a saved
edited document and verify that geometry and native operand agree. Cover both
the host history and kernel replay, including feature identity after undo.
Record the build, actual commands, observations and remaining limits.

## Representation of small radii

A translated homogeneous control net stores
`[X, Y, Z − z₀W, W]` with an integral origin `z₀` in millimetres.
The translation is exact in integer arithmetic and leaves derivatives and
interface conformity invariant. All spans use the same frame, including
untouched spans. The optional field `frame_origin_z_mm` gives the world
height of its origin. A NURBS patch export carrying this frame uses
`selected_column_nurbs_local_frame_v1`. STEP vertices, curves and surfaces
are exported in the original world frame. Viewport picks are converted
to the model frame before matching. A whole-net common divisor may be
cancelled without changing any rational map.

## Desktop replay

Run `python3 scripts/check_solidcraft_edge_history.py PACKAGE.zip EMPTY_DIR`
with the SolidCraft desktop available. The script installs the supplied package
in a disposable profile, drives the actual ribbon entries through the desktop
command API and writes `history-report.json`. It compares the complete STEP
payload after each history transition and measures the solid independently
through the host. The original companion remains the source of the first edit.

Each accepted edit carries the canonical root, its recorded selections and
the resulting native geometry in numbered STEP header comments. The host saves
these and the geometry as a single import feature edit. Short comments also
allow OCCT to read the saved exchange payload. Replaying the recorded operations
checks the current operand. Independent edits can affect separate volume sets
of the same body. A second edit that requires another treatment on an already
modified source volume is refused before the feature is replaced.
