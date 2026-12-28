# Capability · Ordered material cells

An explicit Rust operator for one vertical axis. Use
`columns::material_cells(export, false)` or the offline diagnostic.

```sh
cargo build --offline --locked --profile iter --example layered_section
target/iter/examples/layered_section history.export.json out --cells
target/iter/examples/layered_section history.export.json displaced --cells-relative
target/iter/examples/layered_section history.export.json placed --placed
```

Use a fresh output stem. The `--cells-relative` mode requests certified translation.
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
any motion. This legacy mode never moves individual endpoints.

Use the minimum of all incident radii, straight edge lengths and a
certified lower bound on pairwise tool clearance. The latter is the
largest positive axis gap of the two control boxes. Refuse if separation
cannot be established. This global minimum is conservative for every
local event. Bound both translation and trimmed hull diameter by the
smaller of `COLUMN_RELATIVE × size` and `APPROX`. No upward rounding.
Unsupported combinations and failed searches refuse. Wide plugin storage remains open. See the arc intake below.

## Individual contacts

Use `columns::placed_cells` or `--placed` for the separate, opt-in
owner decision on line/circle contacts. Use exact input decimal tokens
within the existing parser range. Strip a common origin per coordinate
and divide dimensions and coordinate differences by their rational GCD
before encoding. Directions and identifiers keep their original values.
Restore all parents, design corners and distances to mm before returning.
Recheck the physical assembly and refuse failed storage. This route
has no physical quantum floor. The diagnostic requires an identical
JSON round trip before STEP export.

First clip a finite segment by the squared distances at its endpoints
and at the clamped foot. For a remaining irrational quadratic root,
bound the square root with 128 fractional bits, restrict the positive
quadrant net, and project its control hull onto the segment. Require
strictly ordered, disjoint intervals on both clocks with an intervening
rational witness. The midpoint keys serve to label the original atoms.
An event wholly inside a void never enters placement. Require both
supports at retained crossings. Refuse unresolved order, one-sided
vertices, ambiguous ownership and retained irrational circle/circle crossings.

For a retained vertex, bound local size below by the minimum incident
radius, line length and distance to every other finite segment or
distinct circle. Subtract the isolation uncertainty. For a second circle
use the squared radial gap bound (d² − r²)² / (2(d² + r²)).
Search each side of the parameter interval by 56 bisections. Choose
the least denominator in the certified inner interval by continued
fractions. Require the candidate inside its two witness limits. On a
quadrant, chord length increases with angular separation. Both enclosing
tips must lie within the budget of the candidate. This bounds the
trim motion from the true root through the whole continuous move.
A straight atom interpolates its two moving endpoints, so its deviation
is at most their maximum. All z coordinates are unchanged.

Each moving vertex follows the original circle. Use restricted control
hulls over the swept trims to prove the following properties throughout.

- No collapse. Disjoint lines have separated swept hulls. Incident
  branches have strict orientation or a negative dot product.
- For every retained circle, a moving line remains a chord or inside
  the disk, points strictly outwards at a shared end, or has its swept
  hull separated from the disk. Inconclusive cases refuse.
- The circle supports stay fixed and the order on them cannot change.
  Reassemble and apply the same regularity, incidence and quality checks.

Keep the `.contacts.txt` sibling with each body. Every row gives the two
entity IDs, original oriented line endpoints, enclosing root parameters,
placed point, oriented quadrant parameter, squared displacement bound,
squared local scale and whether retained portions of that straight edge
are no longer coplanar. An empty record means exact. Straight source
intervals use orthogonal projection. The original host wall must not be
treated as a single plane when `split_plane` is true. No new IGA admission.

### Checked wide construction

Use `columns::placed_cells_wide(export, cap_mm)` or the explicit offline
command below. The class, clocks, linear and circular placement contract,
optional cap and regularity gates are the same as for `--placed`. Instantiate
the same Rust planner with i128 controls from the first chart candidate
through knot insertion, frame restoration and the final assembly audit.
Use arbitrary precision for cross products of stored coordinates. Preserve
the primitive net gauge and refuse overflow at each conversion. The
ordinary i64 route is unchanged in width. The wide reader shares the
existing JSON grammar. The plugin cannot yet consume out-of-range controls.

```sh
CARGO_PROFILE_ITER_OVERFLOW_CHECKS=true cargo build --profile iter --locked --example wide_columns
target/iter/examples/wide_columns history.export.json out --placed
cargo test --profile iter --locked --test wide_columns --test placed_cells
```

The example requires a lossless native round trip and a sewn STEP before
writing the body, clock, contact evidence and STEP. Split exact boundary
curves at native restrictions. Reuse the shared B-spline writer, group
planar caps and retain the original ruled carriers. Refuse embedded edges
on this wide export. STEP pole conversion uses binary64. A valid shell
still requires an independent material check. Tiny-scale CAD comparisons
use magnified coordinates and must disclose that change.

The regression suite uses 50 seeded boxes in two frames with exact
extrema, the five physical storage probes and the two-flat disk. Reject
incomplete boundary coverage, invalid contact ceilings and horizontal
cuts. A failed operation leaves its history unchanged. Replay the 16
boss cases and check all declared displacements. The earlier global
source rewrite is historical. Keep the route opt-in through independent
replay of the frozen histories and full integration qualification.

## Reproduction

Run `cargo test --profile iter --offline --locked --test material_cells --test placed_cells`.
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

### Contact replay

Use fresh directories. The independent Python check constructs solids
with FreeCAD primitives and polygonal extrusions. It inserts the declared
contacts in the original tool sides and preserves box intersections.
It covers the box/cylinder acceptance set. For the separate gesture set,
supply the SolidCraft reference directory from the preceding check for
all exact cases. Audit the two directed differences on the displaced
reference separately from the contact error on the original input.

```sh
PYTHONPATH=scripts python3 - <<'PY'
from check_placed_cells import generate, replay
exe = "target/iter/examples/layered_section"
public = "tests/regressions/placed_cells"
generate("build/generated-contacts")
replay(exe, public, "build/contacts")
replay(exe, public, "build/rotated", transforms=True)
replay(exe, "build/generated-contacts", "build/seeded")
replay(exe, "tests/regressions/material_cells", "build/scale", scale_series=True)
PY
PYTHONPATH=scripts "$FC_PY" -c 'import sys; sys.path.insert(0,sys.prefix+"/lib"); from check_placed_cells import compare; compare("tests/regressions/placed_cells","build/contacts"); compare("build/generated-contacts","build/seeded"); compare("tests/regressions/material_cells","build/scale","build/check-material-cells","_0")'
CARGO_PROFILE_ITER_OVERFLOW_CHECKS=true cargo build --locked --profile iter --example wide_columns
```

Check at least 50 assembled generated instances, half on round stock
in this 60-case seed. Count refusals by stock, and require zero material
disagreements on successes. Inspect the partition comparison across
10⁻⁶, 10⁻³, 1 and 10³. No inference to held-out coverage.

### Relative contact budget

The default for individual contacts is exactly COLUMN_RELATIVE times local size. Use `--placed --cap-mm 0.001` or `placed_cells_with_cap` with a positive decimal in millimetres to tighten it. Check the ceiling during selection and after physical restoration. Legacy whole-tool translation retains its earlier policy. Replay the scale series and compare the two-flat disk with and without the explicit ceiling.

### Source continuity at placed walls

For proposed cuts and column corners, two straight portions of one entity and source span with adjacent parameter ranges form a single design side. No angular tolerance is used. Retain the actual bend in every chart and certificate. Replay the 16 two-boss histories in tests/regressions/nominal_walls with the checked wide constructor and the 60 seeded histories. Distinct sources remain distinct even at a small angle.

### Hidden circle crossings

On the individual placement path isolate both radical-line quadratics exactly and pair by certified centre-line sign. Split the original membership witnesses and discard an irrational circle pair only when no incident boundary survives. An exposed irrational crossing or ambiguous order refuses. Check the short and long slot volume against rectangle plus disk and keep the exposed intersecting bores refusal.

### Planar column symmetries

For individual placement, retry a rejected column in the other seven
signed permutations of the planar axes. Carry the oriented source
intervals. Restore the physical coordinates and transpose U and V on
reflection to preserve positive orientation. Transpose the knots, grids
and side indices as well. Recheck the tensor body and assembled traces.

Reversing a generated circular quadrant exchanges unequal endpoint
weights. A geometric reflection alone cannot reproduce its opposite
parametrization. If the first build fails, retry the whole arrangement
with the reflected clock on all generated quadrants before splitting.
For the quadratic net multiply control i by (w0/w2)^i. This positive
projective change fixes both endpoints and preserves the circular locus.
Recompute the events, contact bounds and assembly. The interval labels
refer to the selected generated clock. Report it via
`LayeredSection.reflected_clock` and `STEM.clock.txt` (direct or reflected).
No input spline is reparametrized. If both builds fail return the first
error. There is no relaxation of the angle, storage or cost checks.

Run `python3 scripts/check_column_frames.py target/iter/examples/layered_section build/column-frames`
in a fresh directory. Require one verdict per history over eight views
of each of the 60 seeded histories, at least 50 successful histories and
all four translated and rescaled public controls. Compare material with
`check_placed_cells.compare` using the input and result directories.
The gate compares acceptance. Equivalent plans can differ.

### Ordered circular outlines and continuous bands

The SolidCraft adapter accepts an ordered line/arc cycle. Each CCW arc
has one centre index and distinct endpoints at the same positive radius.
Split into rational quadratics no longer than a quadrant, carrying the
source entity through all intervals. The tangent lengths, dot product
and weight ratio certify each circular support. Inconsistent radii,
partially coincident arcs and unproved intersections refuse. For isolated
circle pairs, recover a single exact span only when the partner vanishes
and the surviving support has identical oriented bands and owners on
both sides of the event. The isolation midpoint is never an output vertex.

On the placed path, after both original clocks refuse, propagate cap
contributor sets across adjacent identical height intervals. Remove a
wall only when its two complete material labels agree. Composite caps
report operation_ids, never a guessed single operation_id. The set
describes possible authors across the whole continued band. It cannot
identify a contributor's original subface. Existing contact limits,
physical frame, closed-span regularity checks, incidence and D8 still
apply. This does not qualify a mechanical field or change the default.

Run tests/regressions/closed_arc_columns/check.py with the FreeCAD Python
interpreter, solidcraft-cli on PATH and the wide_columns binary as the
only argument. The supplied public histories come from the ordinary
part review recorded in the December 27 plan. Check all vertical exports
against a fresh independent host STEP, two transverse refusals and an
inconsistent radius. Repeat under a translated quarter turn at double
scale. The seeded generator also varies both lengths and the radius.
Require 50 admitted pairs and retain any D8 refusal in both frames.

December 27 engineering replay (iter profile). The 19 vertical cases
had empty contact records. The seven earlier successes kept identical
body bytes. In the seeded run, 62 of 64 pairs built in both frames.
Two pairs reached the D8 cost limit, including the first failure at
seed index 12 in the initial 50. Keep both refusals. The extension to
64 supplies 50 admitted tests without removing a failing case. This is
a regression suite. The independent 100 and historical 131 gates are open.

## Native analysis in a principal-axis frame

Use `wide_columns history.json output --oriented` to opt in. Without
this flag the vertical contract above stays unchanged. For box operations
and parallel signed coordinate-axis cylinders, `ColumnFrame::align` rotates
the literal coordinates and the three dimensions by a cyclic permutation.
It keeps the saved history intact. Suppressed tools do not select a frame.
Use that same permutation on host seam witnesses. Restore the homogeneous
controls to world coordinates before testing the body and named boundary
regions against SolidCraft or solving the fully spatial parent problem.
The legacy column solver and Hex20 keep their own vertical admission rules.

The frame is a proper rigid motion. Knots, trace directions, weights,
contact budgets and the existing regularity proofs are unchanged. End and
wall labels describe the local construction. Host identity comes from
the operation and an oriented geometric check in world coordinates.
Contact reports use the construction frame. No change to physical
displacement, support directions or gravity is made. The adapter refuses
oblique axes, multiple tool directions and a transverse interpretation of
an XY sketch. It does not construct a Boolean intersection between two
independent swept coordinate systems.

Run `cargo test --test transverse_axis`. Public block and bracket histories
are under tests/regressions/closed_arc_columns/cases. Check their drill
radii and endpoints, native replay, normalized orientation and signed
translation, permutation and scale variants. Both exported STEP files
were valid single solids with zero measured directed material differences
against the corresponding SolidCraft exports in OCCT. No solver accuracy
claim follows from the material check.

A regenerated join may carry redundant split_names only when both name
lists identify the same single nonempty output. Real splits, changed
identities and split metadata on other operations remain unsupported.
