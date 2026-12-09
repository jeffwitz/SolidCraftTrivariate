# Resolved blocker: STEP export of partial design-boundary regions

Status: resolved in the qualified candidate `luna/close-native-blind-pocket`.
The production fix is in `49cf5b0`; multispan regression coverage is in
`3ed1b28`. The result is not yet integrated in `main`.

## Root cause

`split_raw_faces` extracted Bezier cells from a persistent parent before
restricting the parent to each `DesignBoundaryRegion`. Its full-cell
containment predicate then discarded a valid region whenever one of its
bounds crossed a parent span. For example, an exterior region
`[0,1] x [1/2,1]` on a face whose only span is `[0,1] x [0,1]` selected no
cell. The later sewing check correctly reported a boundary edge with only
one use. The region was missing from the derived shell; this was not a defect
in the pocket map, its compact central patch, or its opening treatment.

## Repair

Before extraction, the exporter inserts missing region bounds into a
temporary exact copy of the parent. It builds the region face and its edge
curves from the same restricted representation, and checks that the extracted
cells cover the complete region. An empty or incomplete extraction is an
explicit error, never a silent `continue`. Persistent parents, controls,
knots, identities and geometry remain unchanged; no persistent parent or
interface refinement is introduced.

## Regressions and evidence

- `partial_interface_region_crossing_parent_span_exports_split_step` uses two
  affine prisms of dimensions 10 x 10 x 10 mm and 5 x 10 x 5 mm. The
  independent volume is 1,250 mm^3; the split-edge exporter emits all 11
  design-region faces and the source body equals its pre-export clone.
- The multispan/non-unit restriction regression covers mixed aligned and
  unaligned bounds. The connected pocket witness exports the source, pocket,
  opening fillet and opening chamfer through `export_step_split_edges()`.
- These tests passed on `78ea9c2` and its production ancestor
  `08aed004d1d39599d847b649b8a916643de8b9b6`; see the S4.4 closeout report
  for exact commands and logs.

The native production path is `export_step_split_edges()`. The old
`export_step()` temporary-conforming-view route remains a separate
compatibility diagnostic; its refusal on the connected fillet is not
evidence against the native split-edge exporter.

## Historical pre-fix observations

Before the repair, the two-parent source, pocket, fillet and chamfer all failed
on the split-edge path with `nonmanifold split boundary edge`. The legacy
exporter could produce temporary STEP for the source, pocket and chamfer, but
refused the connected fillet with `legacy view incidence: invalid block
net`. FreeCAD/OCCT independently read the successfully produced legacy files
as closed solids. These historical observations do not qualify the repaired
native exporter; the active Rust regressions now do.

## Remaining scope

This fix qualifies exact extraction of partial design-boundary regions for
the tested connected pocket cases. It does not claim support for every
possible interface topology. New nonmanifold cases must be localized and
reproduced before changing the sewing rules.
