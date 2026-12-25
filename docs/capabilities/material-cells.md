# Capability · Ordered material cells

An explicit Rust operator for one vertical axis. Use
`columns::material_cells(export, false)` or the offline diagnostic.

```sh
cargo build --offline --locked --profile iter --example layered_section
target/iter/examples/layered_section history.export.json out --cells
target/iter/examples/layered_section history.export.json displaced --cells-relative
```

Use a fresh output stem. The second command requests certified motion.
Save stdout with every displaced body. It identifies each translated
feature, vector in millimetres, number of events and squared bound.
The plugin and earlier recipe routes have not switched.

## Admission

One `new_body`, followed by ordered joins and cuts. Read literal boxes,
vertical cylinders and signed extrusions of simple closed XY polygons
and circles on origin or offset planes. Allow several loops within the
same sketch when disjoint or nested. Refuse intersections within that
sketch, incomplete source loops, unresolved references, axes outside
the contract and unsupported active operations. Retain the host's z
origin and out-of-stock tool extents. A suppressed operation contributes
no material. No evaluated constraints, implicit host Boolean or STEP input.

In SolidCraft 0.63 timeline replay, `profiles.type = all` selects **every**
region. It fills nested regions as well. A selected `curves` loop refers to
the region it encloses minus its children. The deepest containing loop
therefore decides membership. Gesture 05 replays as a full plate. A
parity-only prototype would subtract a disk in error. Keep both that
input and actual host exports of a frame and an annulus.

## Construction and checks

1. Orient each loop by the existing proof. Reduce its homogeneous nets.
   Intersect straight segments, including collinear overlaps, and
   rational circular quadrants. Use the radical line for two distinct
   circle supports. Equal circles share the canonical quadrant endpoints.
   Split on rational roots including tangencies and endpoints. Retain
   orientation and all contributing loop memberships on each atom.
2. On each side of an atom, obtain winding by certified chord subdivision
   away from incident profiles. Fold history over consecutive height
   levels. The last applicable operation determines material. Merge
   adjacent occupied slabs. Keep distinct cap authors when matching
   bands. Cancel boundaries common to both sides of the same band.
   Multiple disjoint bands can share the same footprint.
3. Reconstruct closed oriented loops, assign holes to the innermost
   containing component and run the existing regular section planner.
   Split shared trace regions at physical height endpoints, preserving the
   source clock. Require exact trace coverage, positive-height connectivity,
   at most two owners per open wall slab, and the existing assembled-body
   quality and interface checks. Reject ambiguous continuation, missing
   coverage, disconnected material, chart and storage failures.
4. Distinct cap identities may retain extra partitions. An overlapping
   atom retains one representative edge for geometry and incidence.
   Do not use it to identify every original host face. No new analysis
   admission, face picking, solver or persisted format.

## Placement

Exact mode refuses unresolved irrational intersections. Relative mode
currently covers a circular stock and separated straight removals, or
straight stock and separated round removals. Each profile is simple.
Opposite endpoint signs, simple roots, finite-edge interior projection
and swept positive-weight hulls certify topology throughout a rigid
translation. These checks use the original and moved nets before applying
any motion. There is no independent snapping of endpoints.

Use the minimum of all incident radii, straight edge lengths and a
certified lower bound on pairwise tool clearance. The latter is the
largest positive axis gap of the two control boxes. Refuse if separation
cannot be established. This global minimum is conservative for every
local event. Bound both translation and trimmed hull diameter by the
smaller of `COLUMN_RELATIVE × size` and `APPROX`. No upward rounding.
Unsupported combinations and failed searches refuse. General algebraic
event ordering, arbitrary subarcs and storage beyond i64 remain open.

## Reproduction

Run `cargo test --profile iter --offline --locked --test material_cells`.
With FC_PY pointing to a Python environment containing FreeCAD and Part,
run the following from the repository root with a fresh output directory.

```sh
PYTHONPATH=scripts "$FC_PY" -c 'import sys; sys.path.insert(0,sys.prefix+"/lib"); from pathlib import Path; from check_material_cells import run; run(Path("target/iter/examples/layered_section").resolve(),Path("build/check-material-cells"))'
```

The check uses SolidCraft CLI and both FreeCAD STEP differences, a
single valid solid on each side and a separate volume check. The two
horizontal or XZ inputs must refuse. For gesture 24 use the reference
with the certified motions. The generator mixes aligned edges, stacked
additions, tangency, side slots, rotations, scaling and translations.
These are acceptance tests, not coverage claims. See the [switch
blockers](../blockers/2026-12-25-material-cell-switch.md).
