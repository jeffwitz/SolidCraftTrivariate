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
an empty contact-displacement record for the strict planar export, a declared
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

## Explicit review of displaced intersections

The default `snapshot-timeline` call with `{}` retains the active timeline
and tries the complete companion, including moved contacts and height
transitions. On a construction refusal it reports host-only status with
the reason. The checked ribbon option also requests this complete
companion. Passing `{"review_contacts":true}` explicitly requires a
candidate. Passing `{"review_contacts":false}` retains the strict snapshot.
The strict `Construction::place`, explicit `build_placed:true` and the
unplaced column command keep their contracts. The drawing stays editable.
Passing either of the other positive build flags at the same time or
passing a non-Boolean review option refuses before constructing anything.

### Scope and proof

The shared constructor only admits a moved endpoint for a sharp ordered
column placement. The existing per-intersection root isolation, placement
and envelope tests run unchanged. The deterministic per-point allowance
is at most one millionth of the local length, reduced by competing clearances.
The displacement certificate concerns these contact points. It does not
enclose the material error of an arbitrary Boolean chain. The existing
strict positive interval, face trace and STEP checks apply. If the
intersections have moved, reject a terminal finish, missing evidence or a
profile enclosure without [independent support bounds](#independent-profile-and-trim-corrections). The intersection-only API excludes
height transitions. On primary success with an empty movement list, keep the ordinary
candidate and filenames, including the independent regularity verdict
of the applicable constructor.

An explicit review does not write the ordinary snapshot. A construction
refusal returns an error before any file is published.

For a moved candidate the reply records `displaced_contacts` and
`contact_bound_mm2`, the maximum of the rational squared displacement
bounds in square millimetres. The field `contact_axes` gives the two
section axes followed by the extrusion axis in a right-handed local
frame. The record uses these axes in physical millimetres. The exported
body and STEP are in world coordinates. Use the same evidence formatter
as the two offline examples. It contains the identifiers of both spans,
the original segment, an isolating parameter interval, the chosen point,
the arc parameter, squared bound, squared local scale and split-plane flag.
The panel displays the number of moved intersections. A profile bound
cannot stand in for the contact record.

### Reuse and refusals

The plugin prepares all four files under `review.*`, separate from
`placed.*`. It compresses the whole set when any plain member exceeds
the existing host file limit. Check the compressed sizes before writing
the first one. Publish body, STEP and evidence before the unmodified
timeline marker. On any failure discard the entire attempted set. The
plugin cannot promise an atomic group of host writes. Only use the file
names returned by a successful invocation. Require the current source
and the entire evidence record, including the reported number of rows.
FieldCraft still rebuilds from the actual design, checks the host and
resolves the selected surfaces before making an analysis decision.

The seeded Rust tests exercise fifty varied line cuts in three placements,
including translations, a scale change and cyclic axis permutations.
Check root locations against circle and line geometry, both incident
points and world-axis ownership independently. A rational cut retains
its strict output. Invalid input, a conflicting selection, incomplete
records, an oversized compressed payload and a strict moved cut exercise
the refusal paths. A separate host test reads the archived drawings
and edits and optionally the geometries already built by the regular
column replay. Run with the wrapped WASM component and a fresh directory.

```sh
cargo test --locked --offline --release --manifest-path plugins/solidcraft-trivariate/Cargo.toml
python3 tests/regressions/plane_partition/contact_exports.py "$WASM" "$NEW_DIRECTORY" \
    --sections "$WHOLE_REVIEW_OUTPUT"
```

## Sharp transitions in the contact review

The default in **Volumes IGA** is **Include bounded contacts and height
transitions**. The compact French ribbon displays **Inclure les contacts
et les changements de hauteur** when the guest advertises it.
For a sharp extrusion, first use the selected [sketch contacts](#construction-order-from-a-saved-sketch)
when they determine the joint. Otherwise use the
[ordinary layout](#explicit-review-of-displaced-intersections).
The review may continue after a sharp layout failure.
It cannot retry a finish, a contact that failed a later check, a failed
STEP export, a face correspondence error or a failed solve.
`Construction::place` and `Construction::review_contacts` keep their
strict and intersection-only contracts respectively.

The transition construction uses the same [height recovery](#closing-angles-at-an-exposed-height-step)
and [endpoint budget](#bounded-endpoints-of-tangent-segments) as the
geometric audit. A tip moved by at most a millionth of its local size
is still a change to the candidate. Overlapping corrections, a remaining
inexact crossing, an unexplained closure or an unproved local
determinant causes a refusal. There is no separate tolerance in the
plugin. A cyclic permutation of the three coordinate axes restores
controls to the design frame without changing the parameter intervals
of the interface or singular vertices.

### Result and limits

A successful `column_transition` returns the movement count, the
largest squared displacement bound in mm² when nonempty, and the
right-handed section axes. `transition.changes.tsv` contains both
incident addresses, the before and after points in these section axes
and the squared local length. `transition.vertices.txt` preserves the
offline vertex report. Read the structured `singular_span_vertices`
in the command result for the parent and parametric domain.
Zero displacement still requires the separate transition record.
The other files are `transition.body.json`, `transition.step` and
the matching `transition.timeline.json`. The same compression and
source-last rules apply.

The map status distinguishes regular maps, isolated simple zeros
and simple exterior rail contacts. The contact review is experimental and does not establish global
injectivity. The host operand stays unchanged. Independently check
material and resolve all named faces before analysis. The paired
FieldCraft fork calls the same plan by default. It reads a saved design
and independently runs geometry, face and basis checks. The host can
insert analysis-only seams on ordinary columns. A failed seam cannot
restart geometric selection. Never infer a stress at a declared
singular vertex or on a singular rail.

### Checks

The generated test uses 50 sets of tangent features, each with a
translation, rescaling and the three cyclic axis orders. Compare the
physical endpoints with analytic contact locations. Check exact and
moved tips, completeness of the evidence list, the refusal of an invalid
input and the unchanged strict result. The host replay consumes the
output of the [whole drawing check](#whole-drawing-replay). It obtains
the expected squared displacement independently from the endpoint
coordinates, including for rotated sketches. It requires the old
primary failure in strict mode even if the review succeeds.

```sh
cargo test --locked --release --manifest-path plugins/solidcraft-trivariate/Cargo.toml \
    --lib height_tests -- --ignored --test-threads=1
python3 tests/regressions/plane_partition/contact_exports.py "$WASM" "$NEW_DIRECTORY" \
    --sections "$WHOLE_REVIEW_OUTPUT"
```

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

## Continuation and cross-section partition

**Input.** The ordered placement of a one-direction timeline can keep
different material intervals on the two sides of a line or an arc. The
vertical extent and two cap owners are part of each interval. Nominal
planar data use the same normalized frame as the rest of the planner.
An explicit sketch constraint is neither a proof nor a prerequisite.

### Invisible intersections

The existing arrangement labels both sides of each open piece by playing
the ordered operations. A line against a circle can yield two irrational
crossings. Keep both support addresses of *each root separately* while
ordering them with disjoint intervals. A construction point can be dropped
when its partner has no remaining endpoint, both sides continue with the
same occupancy bands and the owners agree. Restrict the original support
to the joined interval. Do not straighten two bent pieces in physical
space. Never discard an active contact bound, a change in height or a
different owner merely because two points are close.

For a **visible** irrational contact the pre-existing local placement
certificate and optional absolute cap still apply. The limit is a millionth
of the local length, reduced by competing clearances. The input arc
enclosure and a Boolean contact movement are separate. Report them
separately, without claiming their sum is bounded by the larger term.
The SolidCraft snapshot and the strict column solver keep their refusal
on nonempty records. The native parent route in the paired FieldCraft
adapter uses `Volumes::build_traced` to retain the contact records. The
adapter reports the count and maximum squared bound separately from the
arc enclosure. It must still match the active design by volume, bounds
and boundary witnesses. A contact record grants no analysis qualification.

### Regular cuts

1. Use the existing exact incident tangents to check the necessary angle
   bound before expensive retries. If the opening in the material is acute,
   at least one incident regular chart has angle at most this opening.
   Its absolute cotangent is at least the cotangent at the corner. Use
   the same condition-number test as the final volume certificate. Apply
   no inference to parallel rays or to a reflex corner.
2. Keep the existing primary layout. On failure, a common normal of
   concentric arc supports proposes a connector. Require the exact root on
   the opposite *span*. A trial cannot move the outline or its source clock.
3. For a general alternative, split long chords and curved spans at rational
   parameters. Propose interior straight diagonals in length order, with
   and without a penalty for poor endpoint angles. Retain all source arcs.
   Pair adjacent triangles across a removable chord when the four actual
   one-sided turns are positive. Prefer pairs that improve the worst sine.
   Unpaired regions use local fans. No global mid-edge pass is required.
4. Ordinary fan midpoints can multiply two large denominators. If no chart
   fits, restrict a single affine edge at a nearby barycentric fraction.
   For denominators a and b choose positive multiples A and B of a and b
   respectively, both between four and five times max(a,b). In
   `(A P + B Q)/(A+B)` both numerator terms are then integral.
   A simple rational near the mean gives a candidate hub. Only these
   *interior* choices vary. No coefficient or point on a profile is rounded.

Floating-point scores rank finite proposals. They never accept an input.
The exact incidence test, oriented coverage of all contour spans, parent
maps with positive weights and strict Jacobian, coefficient-width test,
grid cost limit and distortion certificate remain mandatory. A folded
map or an unproved angle is a refusal. A candidate over the vertex budget
is skipped. The procedure does not promise a layout for every regular
section or an optimum number of cells.

The canonical CAD may use partial parametric rectangles. On a derived
view, `audit_column_faces` rechecks the rational trace identities of the
compact body and builds the existing sharp, conforming analysis complex.
It counts opposite edge cycles independently on whole faces, and requires
exactly one owner on each exterior face and two on the interior. An
over-budget view fails the review independently of CAD placement.
Keep design parents unchanged. This check is geometric. It grants no
accuracy or stress qualification.

### Reproduction of the section checks

Run the following from the repository root with the tools and Python
environment of the [reference replay](../../benchmarks/fem-reference-parts/README.md).

```sh
cargo test --locked --offline --release --lib section_patches::regular::search::tiles
cargo build --locked --offline --release --example wide_columns --example audit_column_faces
python3 tests/regressions/plane_partition/generated.py target/release/examples/wide_columns
python3 tests/regressions/plane_partition/replay.py /tmp/new-section-audit \
    target/release/examples /path/to/material --invariance --aliases
```

The embedded seed changes the aspect and height of 50 convex sections,
each in three frames. The offline seed changes the height, bore and stock
of 50 annular bosses, each in three frames. It compares integrated volume
against the circular segment formula and requires that only the two outer
contacts survive. The public replay saves each real drawing, reopens it,
then uses the exported operations. Compare the original volume by independent
spline integration. For explicit contact displacements, also check both
directions of the OCCT Boolean against the independently rebuilt displaced
operand. Keep the direct subtraction and contact limits in the record.

The two new histories in `tests/regressions/plane_partition` are from
the owner-supplied public sketch review. The other four already occur
byte-for-byte or as identical parsed JSON in the earlier benchmark.
No implementation from the external prototype is linked. The cases
with an angle closing to zero remain diagnostic. The replay lists those
refusals separately and fails on any other refusal or an invalid result.

## Closing angles at an exposed height step

The same review is available offline. `audit_tangent_columns` operates on
the solved SolidCraft timeline, with the column builder's normalization.
The offline tool does not update a CAD operand. No host
face, follow-on finish or mechanical admissibility is inferred from this
result. This particular height-step proof covers a restored endpoint.
An exterior singular line uses the separate [closing angle certificate](#closing-angles-in-saved-sketches).

### Admitted data

An incident segment and circular arc have parallel outward rays at an
end of the arc, or rays within the relative angular neighbourhood used
to propose a transition. The **same** arc, identified by source entity,
span and clock interval, separates two columns with overlapping material
and a change in exposed height. No fixture coordinates are used.
The original contour must admit the ordinary ordered arrangement.
This height-step proof cannot certify an additional displaced crossing.
The [bounded trim proof](#transverse-trim-through-a-radial-enclosure)
applies to a transverse line on a corrected sketch arc in the ordinary arrangement.
The exact mode does not move a single authored endpoint. The sensitivity
of the proposal to the internal layout is a reason for refusal, never
a reason to reduce a certification threshold.

### Trial and recovery

1. Use a temporary pole `T = (7 P + E) / 8` on both sides of the
   identified arc. Here `P` is the affine pole and `E` the endpoint
   opposite the closing angle at `A`. Keep endpoints and weights. This
   opens the trial sector. The fraction only chooses a proposal.
2. Run the existing layout. Retain the source interval, each side's
   height and each lifted boundary rectangle. Insert knots at the ends
   of the exposed spans. If both height ends differ, include an interior
   level in the shared interval.
3. On the exposed section use the affine displacement
   `det(E-A,X-A) / det(E-A,T-A) * (P-T)` on its controls in homogeneous
   form. This fixes both endpoints and maps the trial pole back to the
   original. It commutes with subdivision and elevation, including a
   reversed carrier. Interior walls may move. Extend endpoint motion
   along each separating straight chord in its common affine coordinate.
   Require every exterior side control to match its assigned displacement
   or to be fixed where no transition owns the exposure. Planar caps
   keep their height and boundary.
4. If the determinant check fails, a free planar cap can propose a new
   interior mixed derivative. The first derivatives of a closing corner
   are parallel. Project onto the line perpendicular to those derivatives.
   The first two in-plane terms of the determinant bound that mixed
   projection from both sides. Use their midpoint, with the actual
   weights and first knot widths. This move affects no boundary curve.
   Fixed or coupled controls and shared caps are excluded.
5. Reject incompatible assignments, invalid storage, incomplete
   coverage of the trace rectangles or orientation mismatch. After the
   final motion, recheck every interface by exact rational identities
   and every Bézier span by the determinant certificate. Only a strictly
   positive span or the existing simple isolated vertex certificate is
   eligible. Record each exception with its parent, knot domain and
   coordinates. No zero rail, folded span or indeterminate sign passes.

A derived whole-face view checks incidence without requiring the corner
to admit a further edge finish. The view and the original sharp carrier
now share the exact same propagation. The latter still checks sector
quality. Neither incidence nor local determinant signs stand in for
global injectivity. Integration of the net, the physical boundary and
material comparison remain separate review steps. A successful export
does not qualify a singular basis, stresses or quadrature for elasticity.

### Reproduce a transition

Build both examples and use the same Python environment as above.
The independent oracle for this class uses 50 generated hollow hub and
web geometries at three translated, turned and rescaled placements.
It checks both material corners as exact control vertices, the two
isolated exceptions and the volume from prisms and cylindrical sectors.
Moving the disk axes to either side of the tangent position supplies
six near misses. A refusal must leave the input unchanged and create
no output.

```sh
cargo build --release --example audit_tangent_columns --example audit_column_faces
export PYTHONPATH="$PWD/benchmarks/fem-reference-parts"
python3 tests/regressions/plane_partition/tangent_generated.py \
    target/release/examples/audit_tangent_columns
# From the previous replay, use a fresh destination.
target/release/examples/audit_tangent_columns \
    "$CASES/lever_tangent_top_0/source.json" "$OUT"
target/release/examples/audit_column_faces "$OUT/review.body.json"
```

## Bounded endpoints of tangent segments

The offline transition review can also take a solved polygon and
complete circles. It can propose a nearby common endpoint of a straight
segment and a circle **before** the ordered overlay. It never trusts a
constraint label to create a contact. Only consecutive indexed straight
spans supply candidate corners. A duplicate support assignment, uncertain
endpoint order or unexplained extra intersection is a refusal.

### Endpoints and radius

The radial distance of the corner and angle of an incident segment are
rejection filters. A candidate point comes from a rational parameter of
the **original circle**. Check exact squared distance, radius, both
incident endpoint records and the sign of the outgoing ray after **all**
moves. Keep a true tangent unchanged. For rounded data choose the
nonpenetrating side. There is no assertion of a mathematically exact
tangent to the newly positioned segment. It can meet the circle at a
small positive angle. An almost radial adjacent segment can be placed
through the centre by moving its other endpoint. Rephase a whole circle
only by a rational rotation that preserves its centre and radius. A
translated circle, a trimmed subarc and an unverified second crossing
are outside this recovery.

Use `COLUMN_RELATIVE` times the shorter of the two straight neighbours
as the endpoint budget. At a point on a circle also cap it by the same
fraction of its radius. Record both endpoints and the local squared
length in physical units. Convex interpolation bounds the whole
displacement of a straight segment by its larger endpoint motion.
The reporting API returns the maximum of the squared endpoint movements.
The source file and its original centre, radii and constraints are
unchanged. This is a geometric envelope, not a feature-intent proof.

### Shared corners and physical height

Splitting a circle can put an additional column at an endpoint of one
of its spans. Follow the orientation and parameter range of the actual
vertical interfaces around that point. A coordinate equality check
verifies the mapped address. It cannot supply any missing identity.
Use the same endpoint displacement at every incident address. Restrict
interpolation on a long separator to each occupied chord. Only a
neighbour outside the assigned carriers needs this extra propagation.
Check for multiple addresses for a physical endpoint in one chart.
Unmatched or inconsistent traces remain hard failures.

The physical height levels of the step define a continuous piecewise
linear factor. It is one over the exposed intervals and can be zero
on the common interior. A knot introduced by another wall samples this
factor. Assigning zero at every such knot could agree at both caps and
open the join at mid-height. Final map and trace requirements are the
same as in the exact endpoint review. Positive open spans and isolated
simple vertex certificates do not by themselves qualify a solve.

### Whole drawing replay

The six drawings enter the same replay. `results.json` retains the raw
outcome of the column builder. An offline review is attempted for each
unbuilt geometry, irrespective of its name. `review.json` reports the
two decisions separately. A failure in a mandatory earlier check
continues to fail the command. No direct subtraction result is silently
replaced by the comparison with the adjusted operand.

```sh
cargo build --release --example wide_columns --example audit_tangent_columns \
    --example audit_column_faces
python3 tests/regressions/plane_partition/review.py "$NEW_DIRECTORY" \
    target/release/examples "$MATERIAL" --invariance
python3 tests/regressions/plane_partition/tangent_rounded.py target/release/examples
```

Use the independent OCCT executable from the reference replay for
`MATERIAL`. The latter test generates 50 distinct rotated, rounded
sketches at three translated, turned and rescaled placements each. Six
near misses check refusal without a partial file. The oracle checks
the original analytical material, positions of the translated endpoints
on each circle, the two adjacent length budgets, radial collinearity,
the sign of the outgoing segment and whole-face pairing.

For the public cases, keep the direct OCCT comparison even if it is
inconsistent on nearly coincident faces. Rebuild a second independent
SolidCraft operand with just the reported point motions. Require the
two material differences against it to meet the existing comparison
budget. For each changed polygon segment, moving one endpoint and then
the other sweeps at most two triangles. An exterior point retains the
same winding. Their absolute areas times the extrusion heights give an
independent rational upper bound on the symmetric difference between
the explicit straight-extrusion recipes. Later unions and differences
with unchanged operands cannot enlarge that bound. The bound concerns
the operands only. Integration of the rational cells, agreement with the
B-rep and local determinant proofs are separate checks. No global
injectivity proof is claimed.

## One placement command

For any supported history run the same program in a new directory.
The host snapshot, exported body and split-edge STEP stay together.
Changed intersections require `placed.contacts.txt`. A height transition
requires `changes.tsv` and `vertices.txt` even with no changed endpoints.
Geometric acceptance does not transfer host face names or certify a solve.

```sh
cargo build --locked --offline --release --example replay_native_history
target/release/examples/replay_native_history "$HISTORY" "$NEW_DIRECTORY"
python3 tests/regressions/plane_partition/same_plan.py "$WHOLE_REVIEW_OUTPUT" target/release/examples
```

The regression calls one command per drawing and checks the original
source, control nets, STEP data and displacement records against the
previously checked construction. `--diagnostics` additionally inspects
the separate layout probes. The pinned FEM comparison keeps its own
strict replay front end for the old solver revision.

## Authored tangent guides

The transition builder reads line–circle `tangent` pairs from the original
sketch table before filtering construction curves. Both indices must
resolve to unique curves. The line must be part of a selected loop.
A construction circle supplies a centre and a radius. A complete selected
disk with the same exact support and overlapping height must be found in
the normalized frame before an endpoint can use the declaration. Multiple
owners of a guide or endpoint are ambiguous. A foot on an extended line
does not identify the endpoint of a segment. Nothing here resolves a
SolidCraft design face by proximity.

For a line and a circle, the squared distance to the carrier is checked
by rational arithmetic, including the sign guard before squaring. The
discrepancy may not exceed `COLUMN_RELATIVE` times the smaller of the
segment length and radius. With two adjacent guides the true common
support is attempted first. For centres separated by d, unit normal n
and signed radii r and s, solve n·d = r − s with |n|² = 1. Enumerate
the external and internal branches with a rational square root. Require
a unique pair in the two original local envelopes. Reuse an exact
endpoint. If a square root is unavailable, the bounded contact proposal
can still be used. The declared circle and line control ownership.
The final points must lie on their own circles exactly and every ray
must remain outside its disk with a normalized dot product in
[0, COLUMN_RELATIVE]. Each endpoint movement also satisfies the original
budget, limited by both incident lengths and the radius.

The original source stays editable and unchanged. In a transition,
`sketch-contacts.json` is written when guide witnesses exist. It gives
the two qualified source curve names and the final exact orthogonality
flag. The companion exposes the same `sketch_contacts` array. Read
`changes.tsv` separately to see whether a coordinate moved. With no
applicable declaration the existing support tests remain available.
Unsupported types do not confer permission to repair a contact.

A second proposal may rotate the parameter seams of complete circles.
Select a rational rotation that maximizes the minimum component of the
normalized contact rays in the new frame. All clearances are compared
squared, and concentric circles use the same choice. The locus of a
trimmed arc never changes by rephasing. The trial wall can use a larger
fraction of its chord to avoid an acute temporary corner. The two
exposed ends, original conic and shared regions are rechecked after
restoration. A partial separator incident on a moving carrier endpoint
receives knots at the two limits of its own interval, even if both
owners see the carrier. No strict or singular certificate is relaxed.

The seeded unit generator covers 50 pairs in each of three similarity
frames with integer right triangles as independent normals. Near misses
include a displacement beyond budget, a collapsed common support,
bad references, ambiguous identity and contradictory geometry. The
integration test inserts a construction curve, reverses both references,
and checks the original drawing and all recovered shared traces.

```sh
cargo test --profile iter --lib tangent::guide
cargo test --profile iter --test solidcraft_columns tangencies::
python3 tests/regressions/plane_partition/guided.py target/iter/examples/replay_native_history
```

## Temporary walls and restored spans

A proposed wall between occupied height intervals exists only while
placing a section. Two proofs remain distinct.

- An ordinary published column keeps its full physical refinement
  check. Every column without a verified moving wall follows this rule.
- In an incident column, try the same plan first. If the temporary angle
  or subdivision budget prevents that plan, allow the strict planar
  witness without a proposed physical subdivision. Lift it at the
  actual positive height. Reuse the same domains, endpoints, source
  identities and interval assembly. Recheck the shell, shared traces
  and signed determinants on the restored physical spans. This path
  rejects inverted spans, unclassified zeros and unresolved neighbours.
  A provisional grid has no physical quality report and cannot leave the
  builder as a regular result.

If the first strictly certified carrier has no admissible temporary
dyadic grid, retain its unrefined section for the restoration attempt.
Running the full fallback search in this situation repeatedly built
temporary grids that were discarded before the permanent walls existed.
On any assembly or restoration error after this shortcut, repeat with
the complete cut and orientation search. When a temporary grid is
indeterminate, try the other parameter seam of complete active guide
circles before retrying all orientations. A change of seam preserves
the circle and the chosen contacts. If neither placement succeeds,
repeat each deferred search in its original order. A failed independent
material bound on a completed proposal is final.

This is a proposal change only. It adds no tolerance. The rational and
displaced contacts obey the same physical limit. A strict section and an
isolated simple zero at a height step retain different statuses. This
step supplies no policy for an extended singular set or a stress probe.

The two-radius regression has an exact exterior common tangent even
though the exported endpoints are rounded. The independent area oracle
subtracts two circular segments from the trapezoid between supports.
The seeded transition exercise uses 50 geometries at three placements
and refuses both signs of a gap at the claimed joint.

The rotated three-eye drawing contains two separately constrained
sketch points at each common location. Replay identifies a point by
the extrusion, source sketch and incident pair of lines. This preserves
the two individually bounded edits. No coincidence constraint joins
the two sketches. The temporary geometry is never the reference.
For these separated disks, bores and tangent webs, the independent
test also compares signed lateral intervals at all heights. It checks
line membership, the full circle identity, traversal and multiplicity
in rational arithmetic against the adjusted operands. This check is
for the native body. Independent OpenCASCADE subtraction of the rotated
three-eye STEP and the adjusted host STEP returned both complete inputs
as residuals. The STEP comparison remains inconclusive, including
when the integrated volumes agree. The standard STEP gate stays strict.

```sh
cargo build --locked --offline --profile iter --example audit_tangent_columns --example replay_native_history
python3 tests/regressions/plane_partition/guided.py target/iter/examples/replay_native_history
python3 tests/regressions/plane_partition/tangent_generated.py target/iter/examples/audit_tangent_columns
# Supply the component built from the same commit and a fresh directory.
python3 tests/regressions/plane_partition/contact_guides.py target/iter/examples/replay_native_history "$COMPONENT" "$WORK/guided-host"
```

## Closing angles in saved sketches

A closing angle has nonzero inward derivatives pointing along the
same ray. On a smooth continuation the rays point in opposite directions.
The distinction is exact on the admitted contacts. These are geometric
conditions on the final spans. A short edge, an angle estimate and an
unverified sketch constraint cannot authorize a zero determinant.

### From the drawing to the contact

Resolve each tangent constraint in the original sketch, before removing
construction entities. Only a selected, adjacent line and minor arc or
two minor arcs sharing their actual endpoint can use the new rule.
A relation of two disjoint supports says nothing about a particular
endpoint. The existing guide rule still checks a complete construction
circle against a separate active disk. Exact tangency can also follow
from the controls alone. Keep the saved endpoints and the original
document in all cases.

Check the normalized determinant of the two tangent directions against
COLUMN_RELATIVE. Reject an inconsistent adjacent constraint. If a
closing tangent of a single circular span has been lost in rounding,
intersect its chord bisector with the normal at the shared endpoint.
The direction comes from the adjacent entity. Prefer an arc which
already needed an enclosure. The amended centre and radius must
pass the complete original radial enclosure on the saved rays. Both
endpoints are fixed. Recheck all declarations after fitting the adjacent
arcs. Require an exact common tangent at a closure. A smooth continuation
can retain a bounded angular residual, with its exactness flag false.

A rational minor arc can cross the quadrant boundary when fitted.
Given nonzero equal-length vectors from the tangent pole to the two
endpoints, put d equal to their dot product divided by their squared
length. Require -1 < d < 1 and positive Bernstein weights. Their squared
middle weight divided by the product of the end weights must equal
(1-d)/2. This certifies the complete circular arc. Intersection checks
still use its finite interval. The outline proof can separate two
tangent spans by their common support line if the Bernstein hulls lie
in opposite closed half-planes and one far endpoint lies strictly in
its half-plane. Its coefficient is strictly active on the open curve
and on the homotopy to its chord. Nonadjacent spans still require
separation. Other callers retain the original hull certificate.

### Interior and map validity

A fully exposed carrier restores its original control net for the
whole height after the trial partition. It has only one owner. A
shared height step still has two owners. The common trial wall can be
opened to find a partition. No trial coordinate is accepted as evidence
about the final determinant. Retain the strict partition test away
from the affected columns.

On failure of the first restored net, adjust the mixed derivative
inside free end caps. If two contacts use a common quadratic pole,
insert simple knots to separate their controls. Keep every edge,
every interface and the full height of the exterior conic. Recheck
the restored body, oriented traces and exact Bernstein determinant
over every span. A complete zero side or any other unproved zero set
remains inadmissible. The analysis tests apply separately under the
[native rail profile](parent-spline-analysis.md#simple-exterior-tangent-rails).

### Evidence and replay

The default timeline replay and SolidCraft companion report both
qualified curve identifiers, closing status and exactness of the
profile tangent. These identifiers cannot grant a face selection.
The contact ledger counts changes of endpoint positions separately
from a correction of the centre within the reported profile bound.
The companion lists closed rail intervals on each affected parent.
It does not set the host geometry or analysis approval flags.

The signed area oracle uses one or two quarter circles removed
from a rectangle. Seed 20261231 covers 50 additional profiles in
three frames. The exported drawings include six-place host rounding.
Controls include a missing relation in a rounded profile, a stale
index, a repeated id, a contradiction and a construction entity
inserted before the original curves. Run the scripts in the same
Python environment as the section replays.

~~~sh
cargo test --profile iter --test solidcraft_columns tangencies::
cargo build --profile iter --example replay_native_history
python3 tests/regressions/plane_partition/tangent_profiles.py target/iter/examples/replay_native_history
python3 tests/regressions/plane_partition/contact_profiles.py "$COMPONENT" "$NEW_DIRECTORY"
~~~

## Independent profile and trim corrections

An extrusion may have a rounded sketch and a distinct active cut whose
intersection with a circle cannot be represented in the coefficient
field. Keep the two ledgers. The profile report bounds the change of
support of each affected source arc. The contact certificate bounds the
movement of each changed trim and its incident straight pieces. Each
uses COLUMN_RELATIVE in its own local frame. Both are restored to mm.
Do not add the two tolerances or infer a pointwise trim bound from a
radial bound. No schema or analysis profile changes.

Use the saved sketch before clipping. At a declared joint on a straight
support, reserve a nonempty terminal interval of the original line if
the opposite end needs to move. Choose its rational break in the middle
third of the surviving source interval. The other interval can then
pivot about a fixed point. Preserve both material owners and report any
split plane. A removed joint leaves no new exterior face.

Prove the two operations independent in section coordinates. The full
swept hull of each moving line must be strictly separated from each
corrected source arc's positive-weight control hull expanded by its
enclosure in both coordinates. Include the two incident segments for
each displaced disk guide endpoint. The only exception for an
incident corrected arc needs the [joint bound](#transverse-trim-through-a-radial-enclosure).
There is no composition with an edge finish.

The supporting circle can cover more than the active arc. For fixed
trims check the entire arc hull, allowing a single common fixed endpoint
with disjoint open cones. For a moving pin on a rational quadratic with
positive weights, strict opposite signs at the two source endpoints
give precisely one zero of the line equation on that arc. The signs
must hold on every pair of extreme positions of the line endpoints.
Orientation is affine in each separately. The pin's isolating interval
and the wall checks still apply. Inconclusive separation, a lost
endpoint order or an overlap rejects the proposal. The existing
coverage, trace, determinant and host checks still apply.

The independent regression integrates the final parents and checks
the whole exposed height of each surviving source joint using rational
polar-form extraction of the boundary. A cut through a corrected
arc now has its own near-miss controls. Seed 20261231 supplies
50 further cross-cuts with two scales and axis turns in addition to
the initial frame.

~~~sh
cargo build --profile iter --example replay_native_history
python3 tests/regressions/plane_partition/cut_tangent.py target/iter/examples/replay_native_history --generated
~~~

## Construction order from a saved sketch

Select on the normalized, active profiles. Reuse the same decision in
the companion, the replay tool and the native analysis preparation.
A verified closing angle or a saved guide resolved against an active
disk can supply the first section proposal. A declaration on a smooth
continuation alone cannot. Each proposed movement must be identified
by the two incident source entities and the exact initial endpoint
of a resolved guide. An unrelated inferred movement without this
evidence waits until the ordinary layout has been tried.

Keep the guide support test, ownership check, endpoint isolation,
height matching and final determinant tests. An unusable proposal
does not prevent an independent successful ordinary construction.
No later failure of seam insertion, host correspondence, export or
analysis triggers another construction. The strict geometry and
intersection-only APIs retain their own contracts.

Two equal radii alone cannot establish that the saved direction survived
rounding. Reconstruct the supporting circle only at a declared closing
contact with a measured residual inside COLUMN_RELATIVE. Apply the same
positive weight, exact tangent and full radial checks as for unequal
radii. Keep both arc endpoints fixed. Report a profile enclosure even
if the two original radii agreed. Never infer this correction from
proximity alone.

Run the additional regression after building the replay example. For
50 generated profiles in three frames it constructs the circle centre
analytically, verifies its complete homogeneous identity on the final
boundary spans, and checks volume by a circular segment formula.
Tests also remove the constraint and perturb the supporting line
beyond its budget.

~~~sh
cargo test --profile iter --test solidcraft_columns tangencies::
python3 tests/regressions/plane_partition/rounded_direction.py target/iter/examples/replay_native_history
~~~

## Local weights after a storage refusal

The unaligned wide column planner can retry a planar storage failure.
Keep the existing accepted section, including a solution in a reflected
frame. Apply this retry only when a regular column or a temporary wall
cannot be written on the wide grid. It does not participate in a
request for globally aligned homogeneous weights.

1. Keep the four corners, side durations, half-edge identities, source
   intervals and orientation of the proposed patch. Form the primitive
   integer net of each incident planar piece separately. All its weights
   must be positive.
2. At a joint take the least common multiple of the two incident endpoint
   weights. Let M be the maximum of these multiples on this patch. Choose
   the smallest positive multiple of each local result that is at least M.
   This yields joint weights in [M, 2M). It avoids scaling an entire chain
   by the product of successive endpoint ratios.
3. On each piece take the positive affine Bernstein factor whose endpoints
   are the chosen weights divided by the original endpoint weights.
   Apply it to all three homogeneous coordinates. A constant factor
   preserves the degree. A varying factor adds one degree. At every
   parameter the factor cancels under Cartesian projection. It also
   cancels on all rational restrictions of an interface.
4. The interior Coons map can change. Rebuild and certify every resulting
   span at the required width. Repeat assembly, orientation, incident
   trace, height and final regularity checks as for an unmodified proposal.
   Preserve the refusal if no full certificate fits. A geometric
   displacement allowance never pays for a storage failure.

The test generator uses 50 sets of independently scaled rational sides
in three frames. It checks every parameter by polynomial identity after
cross multiplication. It also covers invalid weights, reversed orientation
and an intrinsically unrepresentable coordinate. Two separate six-place
exports of a tangent web exercise the ordinary command, using an analytic
area and exact signed walls at each occupied height. The changes to their
endpoints are recorded by the sketch adapter before this step.

~~~sh
cargo test --profile iter --lib section_patches::regular::chart::local_tests
cargo build --profile iter --example replay_native_history
python3 tests/regressions/plane_partition/gauge.py target/iter/examples/replay_native_history
~~~

## Interior tangent on a covered boundary

The ordered section may have two outgoing edges at a single point in
one height band. Keep the two circuits only if one is counterclockwise
and the other clockwise, both close independently and both incident
pairs have exactly coincident outward tangents. The opposite copies
of every arc of the inner circuit must belong to one neighbour that
contains the entire height interval and continues past at least one
end. A tangent bore without this continuation remains inadmissible.
A detached wall or more than one such split is unresolved.

Resolve the circle in a saved line and circle constraint before
removing construction curves. A unique active disk with the same
support must overlap the line in height. Compute the perpendicular
foot on the finite segment over the exact coefficient field. An
interior foot at the specified radius requests the contact path
without choosing either end as a pivot. Report the two saved entity
names only after proving the consumed disk arcs, the line on both
sides of the station and the physical location of both singular
vertices. Without a declaration the same exact geometry can be
established by incidence. A circle used only as a sketch helper gives
no boundary identity. No near contact is snapped by this operator.

The trial changes of phase are rational rotations of quadrants of a
complete circle generated by the reader. Both the centre and squared
radius stay fixed. A loop of authored trimmed arcs retains its own
endpoints, including when those arcs cover a complete circle. After
any phase change, repeat the overlay and check the same repeated
station on the same height range.

Propose a straight internal separator between two existing, distinct
points of the circuits away from the contact. Intersections other
than the two ends are forbidden. Check the midpoint in the outer loop
and outside the inner one. Rank candidates by the smallest squared
sine at the four incident rays. Ranking has no acceptance threshold.
A valid separator appears on two opposite walls with equal height,
full coverage and matching parameter intervals. It cannot create an
exposed face, a selection name or an extra physical corner. Reject
unpaired walls and try another separator on a failed restored map.

The completed volume requires the same interface, structure and
determinant certificates as any restored height transition. In this
class every singularity is a simple vertex. Exactly two different
parents meet there for each end of the contact at which the adjoining
column continues. A zero elsewhere, a stationary rail or an
inconclusive certificate invalidates this layout. A point stress at
the contact remains undefined. The geometry result alone grants no
host identity or mechanical qualification.

The regression uses the ordinary timeline command. It compares all
50 seeded profiles and the saved drawing at three placements against
an independent area formula and verifies the locations by projecting
onto the saved segment and reading rational parent endpoints. Both
blind and through negative cuts must return no artifact. Repeat with
the sketch helper to check both identities. The Rust regression also
puts the guide first to exercise the original curve indices.

```sh
cargo test --profile iter --test solidcraft_columns tangencies::
cargo build --profile iter --example replay_native_history
python3 tests/regressions/plane_partition/covered.py target/iter/examples/replay_native_history
python3 tests/regressions/plane_partition/covered.py target/iter/examples/replay_native_history --guides
```

The T2 integration target runs the dedicated `solidcraft_columns`
tangency tests. This includes the negative case where an edited
construction radius contradicts the saved contact on a finite line.
The diagnostic must identify the disagreement and leave the input
untouched.

## Directed side clocks during layout

For an ordered regular face, a side is identified by its two stations
and traversal direction. Its exact parameter intervals may be reused
only during enumeration on that same face. A failed clock stays failed
for the same key. Another layout, gauge, cycle or candidate starts
with an empty table.

A four-corner candidate on a regular face with more than four corners
needs a positive signed turn at each chosen corner. Both incident
endpoint derivatives are positive multiples of the corresponding
control-polygon rays. A nonpositive cross product therefore rules out
a strict closed-span certificate. This test sets no angle threshold.
The same station may remain an internal knot on a side. Fans,
restored tangent contacts and their Jacobian tests are unchanged.

For the local homogeneous map subtract the affine interpolation of
each pair of corners from its horizontal side, blend the two residuals
in the vertical parameter, then add the interpolation of the two
vertical sides. This factors the original Coons formula exactly.
All positive-weight, storage, orientation, partition and material
checks remain in force. No new approximation is introduced.

The `coons::row_tests` generator compares each coefficient with an
independent blossom on 50 inputs and their translated, rotated and
scaled copies. It includes a nonpositive-weight refusal. The
`regular::chart::reuse_tests` checks include identical chords with
different tangent signs. `tests/regressions/plane_partition/contact_guides.py`
exercises both construction and strict refusal on an intersected
rounded profile before and after a 17 degree turn under the normal
SolidCraft plugin limits.

## Through opening in a tangent carrier

A temporary column incident to a closing height transition may have
an inner contour. For one through opening and two compound contours
with five to sixteen pieces each, the planner can connect existing
stations directly. This spends no new intersection parameter on
a source arc. It does not change the outline, height or error budget.

A candidate segment must enter the material half planes of both
incident control rays at each end. The squared sine ranks visible
pairs, without an angular cutoff. Candidate groups visit the two
oriented cycles in opposite order without reusing an endpoint.
A bounded search retains up to 18 groups of two to four segments
after at most 20,000 partial sequences. The section arrangement,
full oriented trace identity and exact determinant checks decide
admission. Local support visibility alone cannot establish it.

First try four outer corners for each regular sector. If the restored
assembly fails after using a station layout, allow other factorizations
on the same visible segments. Preserve the existing complete retry.
All restored cells and their interfaces need the original certificates.
An overwide net, inconsistent guide, unresolved covering or uncertified
Jacobian still fails. Temporary controls never reach the host.

Run `tests/regressions/plane_partition/windows.py REPLAY` with
`REPLAY` pointing to the release example `replay_native_history`.
There are two through openings in straight, quarter-turn and 17 degree
orientations, two stale-guide refusals and 50 seeded variants in three
frames. The oracle compares complete oriented walls in every height
range, reconstructs the radius from each curved span and bounds its
departure from the two nominal radii. It also integrates the material
at two orders and compares it with the area formula. The guest cases
in `contact_guides.py` read the same histories through SolidCraft.

## Circular support at a rounded interior contact

A tangent constraint may join a finite selected line and a construction
circle. Resolve the circle to a unique active complete disk with that
support and overlapping height. Use the orthogonal projection of the
centre inside the segment. An endpoint guide still takes precedence
over a nearby interior projection. The original loop origins, the line
and the centre are immutable.

For a genuine contact on a complete generated circle, try a change of
seam from the radial direction when its length is rational. Keep
concentric generated bores aligned when possible. This changes neither
support nor material. Do not rotate individually drawn arcs. Failure
leaves the other original seam proposals available.

For a rounded contact, let R be the saved radius and D the squared
distance from the centre to the foot. Only an added primitive disk
with a single interior guide can be fitted. Map its complete positive
rational circle by the direct similarity taking a radial vector to
the quarter turn of the new radial vector. Dot and cross products
over the original squared radius give rational coefficients even
when D has no rational square root. Check the centre and D again.
Use the following upper bound on the change of radius.

~~~text
delta = |D - R²| / (R + min(R, D/R))
delta² <= COLUMN_RELATIVE² min(R², D, left², right²)
~~~

Here left and right are distances along the finite line from the foot
to the endpoints. The denominator is positive and at most
`R + sqrt(D)`. The bound applies on every ray. Both ends of the line
must remain strictly outside both disks. For every other selected span
use its control hull expanded by any previous profile enclosure.
Require that hull to be strictly inside the smaller disk or on the
strict outside of a supporting line of the larger one. Refuse coupled
adjustments, movement of a second endpoint, unidentified guides,
nonpositive radius and inconclusive separation.

Keep the unchanged height and boundary checks of the covered contact.
Two isolated certified vertices must be at the declared foot on the
physical step. A through or blind hole reaching the uncovered boundary
does not qualify. Only a restored, confirmed witness can carry a
`radius_bound_mm` in the sketch contact report. The global
`profile_bound_mm` takes the largest of the separate profile bounds.
The endpoint record remains empty for a radius adjustment. These
figures apply to the analysis copy. The editable design and host
comparison requirements are unchanged.

Run `interior_guide.py` from `tests/regressions/plane_partition` with
the absolute path to the executable `replay_native_history`. It
uses the actual original and rotated histories, an exact rational
rotation, 50 seeded stations with both signs of rounding, frame
changes, stale guides and over-budget changes. It computes the foot
from the saved line, checks both physical vertices, compares complete
oriented walls at all heights and integrates the material at two
orders. The same cases with the two special rotations also run
in the real guest through `contact_guides.py`.

When two circuits meet at a covered guide, the trial order favours
separators with angular clearance and balanced child lengths. It
ranks the smallest squared sine at the proposed ends divided by
the larger resulting side count, including the separator. There is
no acceptance threshold on this score. The visibility, material,
support and map tests apply unchanged. Removing only the tangent
relation, with the construction circle still present, leaves both
rational controls byte-identical to their guided reconstructions.
The rounded control must either fail closed or retain its own
independently justified contact, never a borrowed guide.

## Transverse trim through a radial enclosure

A finite line can remove one end of a previously reconciled circular
arc. This is a joint bound for the section construction. It neither
edits the design nor changes the regularity profile, storage or units.
The history must identify one complete positive-weight quadratic
arc with matching end stations and support. Require one interior
event on the line and one on the arc. After clipping, each remaining
declared tangent interval keeps its source direction. A tangent
constraint at the removed end stays in the design history only.

Let the fitted circle have centre `c` and radius `r`. The profile
certificate places every possible source station within distance
`d` of the fitted arc, including all radii between the endpoint
observations on the saved rays. Intersect the complete radial shell
`[r-d,r+d]` with the supporting line. With endpoints `a,b`, write
`v=b-a`, `u=dot(c-a,v)/dot(v,v)` and `h` for the distance to the
line. Use outward rational square roots to enclose

~~~text
u ± sqrt((s² - h²) / dot(v,v))    for r-d <= s <= r+d.
~~~

Require `h < r-d`. The projection of the enlarged control hull must
identify one branch. Its entire interval must be strictly inside
the finite segment and contain the isolator on the fitted circle.
A sign test then proves that this is a crossing on the active arc.

For each pair of extreme positions of the moving line endpoints
require the same strict opposite signs at the two arc ends, with
signed distance margin greater than `d`. Orientation is affine in
either endpoint separately and segment length is convex. Hence
the distance margins hold on the entire product of the two hulls.
A circular arc with opposite endpoint signs crosses once. The
positive-weight quadratic on the fitted support has the same
property. Reject a second event, an ambiguous support, overlap,
a collapsed wall or any unresolved separation from another adjusted
arc. All unrelated moving walls keep their original separation check.

Bound the largest displacement of the line root from its nominal
isolator by `e`. Subtract `e` and the largest profile enclosure from
the local length lower bound. Multiply by `COLUMN_RELATIVE`, apply
any requested absolute cap, and reserve `e` from that single budget
before selecting a rational trim. The squared distance to the trim
is convex on the line interval. Verify both interval ends and report
the combined bound in `bound_mm2`. Include the whole interval in
the moving line hull. The separate profile and trim records are
both required. No extra allowance is granted to the clipping point.

A transverse cut can leave a short curved interval. Retain the
existing two tiling proposals first. If subdivision would insert
a midpoint only because the interval is curved, try the same
two proposals while preserving those short intervals whole.
The chord pitch still splits long intervals. The original boundary
controls, clocks, trim and end stations remain unchanged. Candidate
selection still requires the in-plane and axial certificates,
including restoration of the contact vertices when present.
Skip this additional search if all station lists would coincide.

`cut_tangent.py` checks the short-arc example in three frames.
The tiler tests vary the contour and check exact endpoints and
controls in both trials. The bisection and conservative placement
remain available to earlier drawings.

`joint_trim.py` checks the two saved cuts, then 50 seeded variations
of width, depth, side and height in three frames. It brackets both
endpoint circles directly on the original segment, checks the active
angular sector and the disclosed movement, verifies surviving joints
on the entire height, and compares two volume integrals with a
circular-segment formula. Near-tangent cuts and cuts too close to an
end must fail the joint budget without writing a body.

~~~sh
cargo build --release --example replay_native_history
REPLAY="$PWD/target/release/examples/replay_native_history"
python3 tests/regressions/plane_partition/joint_trim.py "$REPLAY" --generated
python3 tests/regressions/plane_partition/contact_guides.py "$REPLAY" "$COMPONENT" "$GUEST"
~~~

The last command needs the SolidCraft CLI and a new directory. It
creates one editable design and one kernel receipt per control and
runs the same drawings through the installed test host under normal
limits. The FieldCraft check `scripts/check-sketch-guides.py` can
read the receipts with `--from-guest`. A successful receipt alone
does not qualify the study.

### Material ownership of a sketch guide

The consumer of a line-to-circle sketch relation needs the owner of the
**material** circle. A construction circle can follow a tangent constraint
while a separate additive operation retains the original center and
radius. Matching by center alone would also select a concentric removal.

For every verified finite endpoint or interior guide, save the input loop,
span and selected complete disk indices during constraint resolution.
After placement, read both sources from those same prepared loops. Require
a unique pair, the same straight entity and a complete circular support.
Missing or ambiguous origins fail construction. A geometrically inferred
connection has no declared origin and produces no such record. The
ordinary solid, Jacobian classification and analysis eligibility are
unchanged.

`TangentReview::material_guides` gives the original operation and entity
identities, final segment endpoints, disk center, squared radius and
local squared check limit in the original millimetre frame. The limit
uses the smaller of the verified local length and final radius times
the existing relative allowance, squared. It grants no further movement.
`sketch_contacts` also emits `line_operation`, `disk_operation` and
`support_limit_mm2` for these relations. These fields describe the
construction. They do not measure a host solve or prove that either
support is exposed through subsequent cuts. A host should identify
faces by lineage before comparing their plane and cylinder against
the supplied supports.

Run `guided.py` and `interior_guide.py` with the ordinary history
executable as above. Check the owning additive operations on two
and three eye links, rejection of stale references, optional absence
of declarations, and 50 seeded interior contacts in three frames with
an independently computed local limit.

## Mandatory turns before layout

This is an early failure of **one proposed placement** of a tangent
transition. Run it on the surviving column rims including internal holes
after occupancy and removal of hidden extensions. Two consecutive
straight spans with the same endpoint in affine coordinates and nonzero
planar orientation force a turn. Closing the homogeneous gauge can
raise a line to degree two. Include the degree-two representation when
its positive-weight middle pole projects strictly inside the segment.
This is checked exactly, including the last-to-first join. In the current untrimmed prism builder
such a turn has to occur at a section corner. A partition into sides with
only smooth interiors there would contribute whole half-planes, which
cannot produce the transverse angle. The corner interpolates a control.
This argument concerns the clamped sides of this builder only.

Take the primitive homogeneous triple of that point with positive
weight. Any integer row through the point has a positive integer
multiple of that triple as its planar projection. Setting the unused
height to zero and reducing this single row gives a necessary storage
test, independent of gauges elsewhere. The builder stores the section
and then restores the physical frame. Check each of these signed 128-bit
representations separately through the shared net encoder. Keep both
limits inclusive. If either fails, report the column, two source curves
and failing frame before considering interior points. Other placements
and the ordinary construction still have their full checks.

The test ignores collinear neighbours, unmatched endpoints, curved
spans, individual poles and the least common denominator of an entire
rim. It never modifies coordinates, tolerances, contact regularity or
admission to analysis. Passing this check establishes no net certificate.

The generator uses 50 odd-denominator examples in three rotated, translated
and rescaled frames with a separate overflow in the physical frame.
The independent intersection in the
[recorded counterexample](../blockers/2026-12-31-crossing-tangent-webs.md)
checks a surviving turn after tangency placement.

~~~sh
cargo test --profile iter --lib ordered::tangent::capacity::
cargo build --profile iter --example replay_native_history
python3 tests/regressions/plane_partition/mandatory_turns.py target/iter/examples/replay_native_history
python3 tests/counterexamples/crossing_tangent_webs.py
cargo test --profile iter --test solidcraft_columns tangencies::
~~~
