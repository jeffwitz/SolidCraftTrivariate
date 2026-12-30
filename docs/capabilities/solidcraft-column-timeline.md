# Capability · SolidCraft history to material columns

Use `snapshot-timeline` with `{"build_columns":true}` and a dedicated
companion folder to run only the original column export. It reads the live
`timeline.export_script` response, runs the exact column builder and
writes `columns.recipe.json`, `columns.body.json` and `columns.step`.
A successful rerun replaces these exports. Only use the files from a
successful command. A file-system failure may leave partial output.
It never imports a STEP, edits the host solid or promotes a candidate
to a verified operand.

Offline, run `cargo run --profile iter --example layered_section -- export.json out`.
Use the last result of the SolidCraft script, the script itself, or a
`sketch_layers_v2` recipe. Append `--translate` to isolate intake and
write just `out.recipe.json`. This does not certify the Boolean sequence.
All prior offline modes remain explicit. Use a fresh stem per run.

## Scope

- One active stock starting at z = 0. Literal vertical boxes, cylinders
  and signed distance extrusions of one XY origin or offset sketch.
  The latter uses all profiles, ordered closed loops of lines and CCW arcs
  with shared endpoint indices, or circles, excluding construction curves. The exported
  point positions are the snapshot. No constraint solver is run.
- A top addition starts on the stock cap. Cuts are within stock height
  or through raised material. The column operator checks interval
  coverage, overlay, regularity and topology. Its refusals still apply.
- A translated loop retains feature identity. Sketch edges carry their
  source IDs. Quadrants and primitive sides are generated subentities,
  never a claim of host face identity. Suppressed steps are inactive.
- Read numeric tokens and literal length strings exactly. Accept a decimal
  comma or point, signed exponents, a leading sign, optional whitespace
  and a single mm, cm, m, um, µm, μm, nm, in or ft suffix. Unlabelled
  lengths are in millimetres. Convert to rational millimetres before
  normalisation. Directions remain dimensionless. Refuse expressions,
  unknown units and dimensions off the direct recipe reader's quantum. Encode each XYW control net with one
  primitive integer scale. Decimal polygons use degree-one clamped edges.
  Keep integer polygons and integer control nets unchanged in recipe intake.
  Exponents, coefficient sizes and knots retain the existing kernel limits.
- List unsupported active features by step and ID, including foreign
  commands, design omissions, expression dimensions, other axes, selected
  regions, additional stocks, edge treatments and unsupported used sketches.
  No partial recipe on translation failure. No implicit displacement.
- Geometry and closed-span certificates are those of the column operator.
  Host comparison and actual two-direction analysis admission remain separate.
  No mechanical solve. Tests use three actual SolidCraft 0.63 exports,
  the public decimal pair and 50 seeded transformed block histories.

## Terminal floor history in the placed export

For a placed candidate check design omissions, preserve the
complete raw timeline and replay the ordered active suffix with
[the shared finish selection](finish-routing.md). The sharp prefix alone
must satisfy the undisplaced contact rule. A rejected finish never
falls back to the sharp prefix. Only an accepted body reaches STEP
and the three placed files. The compatibility flag `floor_finishes`
identifies any successful edge finish. The `finish_route` distinguishes
the unmodified sharp path, compact charts and an analysis layer copy. The native operand, snapshot format, constant-radius
host controls and analysis status are unchanged. Geometric admissibility,
tolerance and generated pose/refusal tests belong to the same kernel
used offline. This adapter does not infer a radius law.

Run `python3 tests/regressions/closed_arc_columns/rolling_plugin.py COMPONENT FRESH_DIRECTORY`
for ordered host histories alongside the standard installed cases.
Use the same installed command for a design without a terminal edit.

## Active placed export

By default `snapshot-timeline` retains the ordinary snapshot and tries
the full placed candidate. On a construction refusal it reports
`body_status = host only` with its reason and does not publish new
placed files. Do not read an earlier result as the current design.
Read the full reason from the reply. The Model ribbon action **Volumes
IGA** reports the number of parents, which regularity check was applied,
and whether verification in FieldCraft is pending. Its geometry panel
reports the construction role, files and any declared profile bound in mm.
This last number concerns the generating curves. It is not a displacement
bound at a grazing intersection. The absence of a bound is reported as
such. Do not infer analysis admissibility from the regularity field.
A mechanical summary and this panel hide each other on activation.
A model change clears both sets of data. The listener
never rebuilds the model. The ribbon preview does not grant permission
to solve on a B-rep alone.
Pass `{"build_placed":true}` for a strict placed export or
`{"build_placed":false}` for just the ordinary snapshot.
Combining the two build options refuses. On the active timeline use
the same checked wide constructor as wide_columns --placed. Require
an empty contact-displacement record for planar columns, a declared
profile bound for bounded spatial sweeps, verified orientation and a successful
split-edge STEP export before writing placed.body.json, placed.step
and placed.timeline.json into the companion grant. If any candidate
file exceeds the host limit of 1 MiB, prepare three gzip streams before
writing anything from the bundle. All three names gain the .gz suffix
and the result reports compression=gzip. Check each resulting length.
An oversized bundle is refused. The automatic snapshot timeline.json
still uses the original plain format and has the same host file limit.
Write the complete source marker last. Never mix variants or trust a
previous marker without matching the current history. Treat this as a
candidate. The response explicitly withholds host verification and
analysis admission. Never reuse any files on command failure. A write
failure can leave partial files. No design edits, promotion, parameter
refitting, route switch or budget override.

Build for wasm32-unknown-unknown and wrap the component as described in
the plugin README. Use tests/regressions/closed_arc_columns/installed_plugin.py
with the component, a directory containing the six public .sc study
designs and a fresh stage directory. It exercises the host's actual
timeline.export_script and tests all three companion outputs.
The generated geometry, invariance, material and near-miss checks
are shared with the placed operator. The installed FieldCraft companion
independently rebuilds from the saved revision. It never trusts a candidate
left by an earlier invocation.

The full installed suite must also supply parameters for the seven
tree entries. With no selected history row they must reject the request
before editing. The source-sketch.sc control already contains one solid
(552 mm³ from solidcraft-cli run). Check the missing-selection diagnostic
and preserve that body count. This exercises the missing-selection path
only. It does not validate successful desktop history edits.

## Named straight edges and upright corners

The terminal history resolver uses two incident owner names, signed
Cartesian faces and an interior edge point. A full exposed parent edge
uses the exact Whole route. Three consistent exterior bevel picks at
one vertex use BevelVertex. Their existing certificates still apply.
A set of upright picks on the final XY prismatic profile must also hit
both exposed side traces of the sharp operand. Check exact replay before
trimming the incident segments. Insert a circular rational quarter or
a straight setback, rebuild through the shared arrangement and transfer
the finish owner. Subsequent bottom edits see this new complex.
Conflicting signs, clipped corners, exhausted spans, stale bodies and
displaced contacts refuse. A rotated floor remains a floor even if the
pair of signed names would also describe an XY corner. No distance-only
matching or tolerance relaxation. The ordinary regularity checks apply
to the new profile and the separate contact rules to the floor.

The generated rolling and junction suites cover the underlying operators.
The adapter replay in compact_floor checks the full edge, four upright
edges, a second floor operation and three invalid witnesses. The paired
engine tests start with SolidCraft commands and exercise named supports.

## Two separated sweep directions

An additional placement route accepts one rectangular stock followed by
box edits and signed Cartesian cylinders with two distinct directions.
There must be a clear principal plane through the interior of the stock
between the complete tool bounds, including any added material. Choose
the largest available gap whose midpoint is on the host grid. On each
side preserve the input order, identities and original frame. Slice
only the stock and restore each independently built complex to world
coordinates. Reject suppressed-only or incomplete histories, reused
identities, an unavailable separator, displaced contacts, unsupported
edits or a control hull extending into the opposite half-space.

Rectangles on the common plane propose pairwise restrictions and
signed permutations. Remove both artificial boundaries and check
exact rational trace equality, complete coverage and orientation.
No physical surface is inferred from proximity. These checks are
structural. The regularity of each half is unchanged by the direct
coordinate permutation. FieldCraft separately checks the host volume,
boundary, selected areas and analysis admissibility. A trimmed face
that has no complete native cover refuses. Terminal finishes in this
separated route are outside the contract. An explicit call to
`separated` continues to refuse a crossing. Placed host commands use the
[operation dispatcher](operation-dispatch.md) so an absent separating
plane can lead to the exact bore or synchronized profile constructor.

Run `cargo test --test separated_sweeps` for two public histories,
a crossing refusal, STEP serialization and 50 seeded cyclic rotations,
translations and scales. The paired engine exercises a pressure on
one end of the stock and a support spanning both halves.

## Requested and resolved stock names

Capability. A SolidCraft 0.63 history in format 90 can record an
explicit name twice on the initial stock. Check the host release pair,
the `new_body` operation, the single nonblank output and the exact
equality of both name lists in the common history bridge. Remove only
the redundant request from the local feature view. All dimensional
fields, IDs, cutting tools, subsequent bevels, timeline contents and
the host body itself retain their original meaning.

Reject a mismatched release, a different requested name, an empty or
multiple request and a repeated request on a join or cut. This adds
no distance tolerance or new geometry. Use the same regularity,
profile bound, host verification and analysis checks as for an unnamed
stock. FieldCraft already supplies evaluated names from its own editor
document. The plugin also receives requests in live timeline exports.

Run `cargo test --locked --offline --release --test transverse_axis`.
The seeded generator compares the complete control nets, interfaces and
names in 54 pairs of signed, scaled and translated timelines through
axis permutations. A boss with a previous chamfer and a later finish
must produce the original placed body and refuse ambiguous identities
without writing to the input.

## Rounded sketch radii

An exported CCW arc can carry a centre and two incident points rounded
separately by the authoring application. Use the actual indexed points.
An arc with equal squared radii retains its controls and clock. Otherwise
let `r` be the smaller endpoint radius and `R` the larger, relative to the
saved centre O. Use `e = COLUMN_RELATIVE` (one millionth). Require positive
radii, two distinct endpoints, and `R <= (1 + e) r`. There is no lower
bound in millimetres. This is a local **input arc** budget. It does not
certify a Boolean intersection, the intention of an unsolved constraint,
a propagated offset or a stress result.

### Entire-arc test

The endpoints A and B stay fixed, including their links to other entities.
Propose centres on the perpendicular bisector. With J the positive quarter turn,
write `C = (A + B + s J(B - A)) / 2`. Project O to start the search, then
try simple rational parameters near that projection. The choice of pole or
its storage cost cannot admit the arc. On the candidate circle of radius
rho about C require `|C - O| < rho`. A ray from O then meets the circle exactly
once and increasing polar angle traces the specified CCW interval.

Prove `R - e r <= |X - O| <= (1 + e) r` **for every X on that interval**.
The endpoints and the two directions parallel and antiparallel to C − O
that lie in the sweep exhaust the extrema. Oriented cross products select
the extrema even on a major arc. Bound the radical term in
`rho² + |C - O|² ± 2 rho |C - O|` by exact sign and squared comparisons.
The lower limit uses an outward rational enclosure of R/r. Hence projection
along the same ray differs by at most e r from either saved radius.
The largest enclosure is returned in physical millimetres. An explicit
absolute cap is an additional check. A nearly complete turn on a short
chord can fail the interval test even when the endpoint difference passes.

Use positive quadratic Bézier spans. Where needed, the last span of a repaired
arc can use a projective clock with weights proportional to
`1, lambda, lambda² (1 + t²)` for half-angle tangent t and
`1/2 < lambda <= 1`. Every source interval remains present. In the column
planner only, two forward tangents on the same loop with sine at most e
at an arc join may continue along one side. This changes corner selection
only. No point is welded, no knot is deleted and no C1 claim follows.
The complete section, interface and closed-span quality checks still apply.

### Reporting and exclusions

`timeline_with_enclosure` returns the recipe and optional bound. The
existing exact-only `timeline_recipe` refuses a correction. The placed
and column exports, offline drivers and analysis adapter disclose the
input limit separately from the contact record. Retain the original
timeline, including the recorded centre. A terminal bevel already using
a separate support bound cannot silently replace this one. Separate-axis
paths still require exact sketch profiles. Missing rays, excessive
discrepancy, uncertified sweeps, coefficient overflows, and failed
orientation or cover checks remain refusals. The host review rule for
displaced contacts is unchanged.

### Reproduction

Run `cargo test --locked --offline --release --test solidcraft_columns`.
The seeded sector test exercises minor and major arcs and two transformed
copies of every draw. It checks positions on the returned conics against
both original radii and checks monotonicity independently. Rejection cases
retain the input. The placed fixture covers the reopened export and a
tighter absolute cap. For six design poses and 50 seeded dimensions, angles
and offsets, use SolidCraft CLI and the independent OCCT utility from the
[public replay](../../benchmarks/fem-reference-parts/README.md).

```sh
cargo build --locked --offline --release --example replay_native_history
python3 tests/regressions/closed_arc_columns/rounded_profiles.py \
    target/release/examples/replay_native_history /path/to/material
```

The independent quarter-turn construction uses the saved chords and
the prescribed turn to construct a reference drawing through SolidCraft.
Test both directed material differences against it and check the volume
of the original drawing separately. Near-coincident Booleans on the raw
STEP alone are inconclusive. The underlying full-interval proof is the
radial bound above.
