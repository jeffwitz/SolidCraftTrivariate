# A strong displacement field for vertical columns

Kind · Capability (offline mechanics, lot A)

## Contract

The standalone Rust tool reads one native body at a time through the checked
i128 reader. Supply an audited, injective column assembly with a manifold
material boundary. Coincident physical nodes at a common height must denote
the same material point. This excludes cracks, contacts between separate
solids and point or edge hinges. Use millimetres and a positive target spacing.

* Parents have unit domains, positive weights, degree one through three in
  the plane and degree one in height. Every axial control row must be an
  upright affine extrusion with constant homogeneous planar controls.
* Only lateral interfaces are admitted. Their exact interface records must
  cover the complete physical height overlap; a record may cover only one
  tile of that overlap. Partial planar ranges and reversed planar coordinates
  are allowed. Refuse swapped axes, unsupported parameter reversals, embedded
  edges, an inconsistent orientation cycle, a missing cover or a nonpositive
  sampled determinant.
* Geometry stays immutable. Exact native validation checks stored incidences
  and coverage. The tool relies on the constructor for geometric validity
  and regularity. Sampled determinants diagnose a failure and cannot prove
  regularity. Singular analysis, general solids and host admission are open.

## Exact trace coverage split into height spans

**Kind · Capability.** A lateral parent-to-parent interface may be represented
by several exact interface records when their physical height spans partition
the complete common height of the two parents. The records must describe the
same exact planar side relation, including its endpoint correspondence and
orientation. The solver groups those records by that relation, proves that
the sorted spans cover the common height exactly once, then creates one strong
trace relation for the complete overlap. The field remains conforming: no
mortar, Nitsche, penalty or multiplier is introduced.

Admission uses exact rational comparisons. A gap, overlap, duplicate span,
inconsistent common height, absent side, nonvertical contact, swapped axes,
unsupported second-side reversal, or conflicting endpoint map is refused
before assembly. A first-side reversal is normalized by the existing
orientation map.
No tolerance is used to bridge a gap. Geometry is not modified. This contract
does not certify body/history correspondence, a strict positive Jacobian, or
stress accuracy near singular rails; those remain separate checks.

Qualification for this extension consists of 50 seeded two-parent cases with
two through six exact height tiles, plane-axis quarter turns, translations,
and uniform scales from 1e-6 to 1e6; gap and duplicate near-misses; and native
solves of `rod_tangent` and `lever_tangent_top` at 20 mm. Require one shared
trace for each generated case, native structure validation for the public
bodies, relative residual below 1e-8 and sampled trace jump below 1e-8. These
are operator and solve regressions, not a general mechanics or host
qualification.

Reproduce the focused coverage checks from the repository root with

```sh
cargo test --locked --offline --manifest-path tools/column-elasticity/Cargo.toml --lib partial_height -- --nocapture
```

## Field and numerical checks

Subdivide each native span from its longest sampled planar polyline.
Use the maximum planar degree of the body with a floor of two. Work in
exact rationals through Bezier extraction, side subdivision, propagation
of interface marks, node identity and denominator selection. The first
side in stored traversal order supplies one denominator per elementary
interval. Reversing a side reverses the order of its weights and nodes.
A rational trace in this space reproduces both coordinates since the
source homogeneous polynomial has degree at most the field degree.

Start from nodal rational interpolation inside each cell. Lift the
difference between each shared trace and its interpolated interior trace
by the endpoint Lagrange function in the transverse coordinate. Corrections
vanish at both ends. Restricting to a side therefore recovers its shared
trace. Tensor with one Q2 grid over the union of physical column levels.
Only occupied slabs contribute degrees of freedom. This imposes strong
continuity without multipliers, penalties or a change to the solid.

Use binary64 for the field, quadrature and sparse Cholesky solve. The
subdivision count uses the prototype's dimensionless 1e-9 integer tie
break. Integrate with five Gauss points on each planar subinterval per
direction and four in height. Compare all trace coefficients at three
interior stations per segment. Check the partition of unity, coordinates
and physical gradients at quadrature points in both factors. Their tensor
product reproduces rigid motions and uniform strain. These are numerical
regressions. Refuse nonfinite results, errors above 1e-8, nonpositive
work, relative residual above 1e-8 or exceeded mesh and assembly budgets.

The single linear isotropic test uses E = 210000 MPa and Poisson ratio
0.3. Apply an isotropic elastic bed of amplitude 20000 near minimum x
and a downward volume force of amplitude one near maximum x. Both decay
as exp(−(distance / quarter width)²) from the respective extremum of the
planar nodes. Work is fᵀu. This case has no clamp or surface pressure.

## Reproduction

From the repository root with a release build and Python 3.10 or later
for the optional regression driver, run

```sh
tool=tools/column-elasticity
cargo test --release --locked --manifest-path "$tool/Cargo.toml"
cargo build --release --locked --manifest-path "$tool/Cargo.toml"
cargo build --release --locked --example wide_columns
python3 "$tool/replay.py" "$tool/target/release/column-elasticity" \
    --builder target/release/examples/wide_columns
```

The seeded tests solve 50 stepped pairs in two translated, rotated and
scaled frames. Check volume and degree counts analytically and refuse
tilted columns, invalid spacing and incompatible heights. The public
driver uses 11 histories from tests/regressions at both 4 and 6 mm.
The driver regenerates all bodies through the checked-width constructor.
The two-flat disk snapshot from the checked-width experiment at
`5b0b3e497` serves only as an expected value in the constructor regression.
To test independent native files, replace the builder arguments with
`--bodies DIRECTORY`.

The reviewer supplied `column_field.py` in `CdC_calcul_pour_Astra.zip`.
For each stored body and spacing h, instantiate Model(body,h) and call
solve with the two functions from load_case(model.xy). The frozen text
table records spacing, stem, active scalar unknown count across all
components, work, volume, shared segments and changed denominators.
Require identical counts and relative errors at most 1e-8 in work and
volume. For a single solve run `column-elasticity 4 file.body.json`.
Output gives path, unknowns, work, volume, relative residual, shared
segments, changed denominators, maximum sampled jump and affine error.

This standalone package isolates the numerical dependencies from the
kernel and plugin. It uses faer 0.24.4 from crates.io under MIT for
binary64 symmetric positive definite systems. Cargo.lock records exact
dependency versions and checksums. Retain the MIT copyright and license
notice with any redistributed copies and review transitive notices before
distribution. The Python prototype remains an external regression oracle.

## Optional smooth cubic field

Use `column-elasticity --cubic H BODY...` for the same vertical input
contract. Units, material, body force, support and output fields are as
above. Keep the existing route without the flag. The cubic field uses
the x range of the coarse cubic stations for the load. Check the same
physical range before comparing different fields on curved boundaries.

Use simple analysis knots within each original smooth span and each
occupied height interval. Allow one cell per direction. Count from
eight chords along each of three lines in each planar direction and
independently on each common trace piece. The cubic Lagrange blossom
converts the native homogeneous samples into spline coefficients.
Each interior coefficient contributes its weighted numerator. Replace
each boundary row by the endpoint function times its native side
denominator times the common physical spline trace. Subtract the four
corner contributions once, then divide by the native denominator.
Restricting to a side cancels the two adjacent corner terms. The common
rational trace remains with no multiplier. At contact marks a C0 break
can extend into the first transverse cell. No global C2 guarantee.
The field does not modify CAD controls or add parents.

Keep the exact incidence graph, existing residual and patch limits,
six-point planar quadrature over the union of breaks and four-point
axial quadrature, including axial quadratic reproduction. Refuse nonpositive
weights and sampled determinants, collapsed trace ranges, invalid spacing
and excess assembly budgets. Limit the interior control grid to 2048 per
span and the sum of squared planar basis counts to four million.
No new regularity certificate or singular-map support.

Run the 50 seeded stepped pairs, two frames, knot reproduction and negative
controls with the Rust tests. Run `cubic_replay.py SOLVER --builder BUILDER`
in this tool directory for the two public partial-wall cases at 6 and
4 mm. The independent Python control values come from the frozen partial
column study at c51029347. Both counts and work must agree. These checks
are engineering regressions only.

## Optional stress refinement

Use `--adaptive H BODY...` with the cubic input and refusals above.
Compute both H and 2H/3 fields. In each occupied planar span take the
maximum squared Frobenius change of Cauchy stress on the tensor product of
the 5%, 50%, 95% stations of each finer cell in all three directions.
Sort by decreasing score with ties in span order. Select the shortest
prefix containing half their sum. Skip a zero total. Double the selected
in-plane interval counts on the finer field and the counts of incident
shared trace roots, leaving the height grid unchanged. Reassemble and
solve once. Report marked spans and their unsquared changes on stderr.
This heuristic has no tolerance guarantee. Coincident grids can give
zero change and a localized error can remain between stations.

For either cubic option insert repeated `--at PARENT U V Z` before H,
using native parent parameters and physical height. Print position,
displacement and row-major stress on stderr. A knot returns the first
incident span in traversal order. Use separate parent IDs to inspect both
sides of a wall. Reject outside probes, nonfinite changes and budget
overruns. Keep the same regularity limits and immutable source.

Run the 50 seeded partial pairs and transformed copies with Cargo.
`adaptive_replay.py SOLVER PATH_TO_CUBIC_PARTIAL_OUTPUTS` additionally
checks 200 common interior stations per body against saved Python fields
at H=6 and H=4, and reports the changes relative to the independent
tetrahedral arrays. FEM data are read only after marking and solving.
The replay does not rank solvers or certify stress accuracy.

## Optional pressure on horizontal caps

In tools/column-elasticity run cargo build --release --locked and use
column-elasticity --faces CLAMP PRESSURE MPa H body.json. The two
selectors address all complete lower and upper caps respectively at
one physical level by operation ID. A composite cap requires the whole
ordered list separated by commas. This is a face group, never a guess at
a subface. Restriction, missing identity, conflicting heights, duplicate
regions and nonpositive or nonfinite pressure refuse. The CLI consumes
verified histories offline. It cannot establish persistent host identity.

Use the cubic strong field, with no distributed foundation or body force.
Integrate pressure against the actual horizontal area and all trace
corrections. Fix every displacement component on the lower cap by
elimination. Retain the full stiffness blocks for reaction recovery.
Check free residual and relative vector resultant against 1e-8.
The block buffer is bounded by the previous triplet memory budget.
Map regularity and analysis restrictions are unchanged. Test 50 seeded
stepped solids with a partial interface in two frames, analytical
resultants, zero fixed displacement, cubic work scaling and negative
selection tests. Independent comparisons are in the
[face study](../results/column-face-loads/protocol.md).

### Optional refinement around a pressure group

Pass --resolve-load after the pressure in --faces mode to mark all
charts belonging to a loaded parent and to each direct neighbour linked
by a vertical native interface. Use the existing factor-two planar
refinement there and the same shared trace registry. Double the axial
count in every occupied slab to keep the strong height trace. Do not
change any control, parent, face author, geometry tolerance or automatic
mesh policy. The 50 seeded two-frame steps check both incident charts,
the axial subdivisions and the force. This flag is an explicit experiment,
independent of the saved 4 mm study.

### Optional directional grading at a loaded step

For an audited regular vertical body use `--faces FIXED LOADED MPa
--grade both` before the optional display and probe arguments.
The mode includes the pressure footprint above. It needs a root of a
vertical trace shared by a loaded cap chart and a column spanning
the cap elevation strictly in its interior. Reject an absent pressure
group, a top cap without such a neighbour, unknown modes and existing
budget overruns. No model-specific selection, new geometry, partial
pressure patch, change in regularity mode or new tolerance.

* `planar` inserts two simple knots at 1/16 and 1/4 of the incident
  end interval in each chart direction across a marked wall. A partial
  wall marks the corresponding side of the entire chart. Other trace
  pieces ending on that wall receive the same grading at those ends.
  Store the trace clock once per root and reverse knots with controls.
* `height` adds the same knots from the loaded elevation into both
  neighbouring slabs across the part, retaining one height clock.
* `both` applies both rules. Integrate over the union of the actual
  interior and trace breaks with physical subinterval lengths. Sample
  the resulting field on its own knot grid for VTU display.

Test 50 generated steps in two translated, rotated and rescaled frames
with reversed parameter directions, resultant and work scaling,
fixed displacements, trace agreement, cubic reproduction including
endpoints, unchanged native serialization and explicit refusals.
Independent comparison and its limits are in the
[loaded-step study](../results/pressure-shoulder/README.md).
The offline flag leaves the saved study, desktop and default solver
unchanged. No guaranteed accuracy or sharp-edge stress admission.

## Optional FieldCraft host library

The standalone crate also exposes `host`. This pilot accepts one undeformed
vertical column solid built from the exported design history. Use mm, N and
MPa. Build once, inspect the exposed horizontal caps and exterior wall regions with their operation
lineage, then prepare the cubic system for a chosen positive spacing and
loaded cap set. Grading needs one loaded upper level. Uniform spacing also
accepts bottom loads. The prepared object owns the integration data used for
volume, area, first moments and stiffness. The application must check the
active design before calling solve. Body checks are diagnostics and leave
the native geometry and its regularity certificate unchanged.

The caller supplies Young's modulus, Poisson's ratio and a map from
exposed surfaces to prescribed translation components in mm. A fixed
support prescribes all three to zero. Symmetry and frictionless supports
on axis-normal planes fix just the normal component. A clamped cap can
still use the previous entry point. Integrate constant volume force in
N/mm³, constant traction in MPa and inward pressure. Wall quadrature
uses the varying oriented normal, including on closed cylinders whose
resultant vanishes. Use the actual boundary subdomain, split height
intervals at the ends of active regions and integrate the shared cubic
trace per knot span. Refuse supports cutting across a trace segment.
The rank of the constrained rigid motions must be six. Reject conflicting
prescriptions at shared coefficients. Attribute a constrained component
to one support only for reaction totals. Include imposed motions in the
elastic work. Count active tensor spans separately from display samples
and from extra quadrature subdivisions.

Reject displaced contacts,
partial caps, unknown or internal selections, changes to the prepared load
set, overlaps, unsupported material parameters and missing restraints.
The admitted analysis is the same regular strong cubic field as above.
The host can query displacements and all six stress components with a
specified surface reach. No peak stress admission at a sharp edge follows.
The CLI and library share assembly and the support balance check.

The [adapter](https://github.com/jeffwitz/fieldcraft/tree/370bef3673d4b42a6502a085a9c0145aed571755)
first checks for a construction source. A STEP or IGES boundary and an
active import operation cannot supply native volumes. Reject an absent
source, rebuild failures, partitions and unsupported active operations.
Candidate status alone establishes no geometric or analysis certificate.
The adapter matches lineage before testing position. It compares native and design
volume, extents and sampled boundary distances. For every selected face
it checks exclusive surface assignment, oriented area, area and centroid against the
tessellation. These checks use the adapter's chord tolerance envelope
(four chord tolerances for sampled points and centroids) and a 0.5%
relative area/volume guard. The guard is for host agreement only.
Integrate pressure and traction directly. Normalize each total force
using its native group area. Apply the load to the native basis and
check the resultant and support equilibrium.

Run `cargo test --release --locked --offline --lib` in
`tools/column-elasticity`. The host tests include 50 seeded steps,
each repeated after scaling, rotation and translation, with analytic
volumes, loaded areas, first moments, vector loads and reactions.
The wall tests cover 50 seeded steps in both frames with exposed side
pressure, symmetry, gravity and force balance. A separate imposed
extension checks the interior displacement, stress and strain energy.
A missing restraint or unknown region must fail. Invalid selections must leave the body unchanged. See the
[host decision](../decisions/2026-12-27-fieldcraft-step.md).

## Optional grading at restraints and inside edges

For the smooth cubic host space, resolve the named surfaces on a uniform
assembly first. Pass whole fixed caps and aligned side regions, the inside
edge flag, or both to `Volumes::refine_edges`. Host checks still apply.
Refuse missing surfaces, a restraint splitting an elementary trace, open
or branching wall loops during corner classification and changed wall
ownership. No new geometric tolerance or singular-map admission.

Mark cap perimeters by single incidence and wall borders by their end
stations and elevations. For inside edges, find cap levels strictly
interior to a neighbouring column and right turns along oriented exposed
wall loops in every occupied height interval. The turn uses exact
rational tangents on the cubic trace. Insert simple knots at fractions
1/64, 1/16 and 1/4 of an incident base interval from each marked end.
Keep shared displacement traces across partial interfaces. A tensor
direction can extend across a block and all columns share axial levels.
This is targeted knot insertion without a bound on global propagation.
It changes neither the design nor the default uniform field.

Check the classifier on 50 seeded steps in two frames, knot reversal,
missing restraints, preservation of volume and wall ownership. The
FieldCraft fork exposes `clamps`, `reentrant` and `edges` on an IGA step.
The slot check is a displacement and energy threshold on one input,
not an error estimate or a local stress qualification.

## Analysis windows on split host walls

`Volumes::with_wall_cuts` consumes a temporary analysis view. Supply
vertical window indices and interior rational stations in parent
coordinates. Split the exposed windows only and propagate their endpoints
over oriented connected traces before constructing the cubic basis. A
condition covering several fragments uses the same shared trace node at
each common endpoint. A single fragment retains its own integration
support and reaction. Original parent maps and stored CAD revisions are
unchanged. Reject cap cuts, unknown regions, end or out-of-domain cuts,
and any unresolved trace. The adapter verifies geometric agreement with
the host after numerical inversion. No new design tolerance or change of
regularity. Exercise 50 seeded cuts with frame and scale changes.

## Qualification in integration and T3

`make check-integration` runs the planar history, section/history certificate, and layered-body integration tests with `T3_CHECKED_PROFILE=1`, so the certificate test exercises all 24 seeds per generated family. The same target runs the complete `tools/column-elasticity` library suite. The T3 driver includes that nested library suite as a named serial check; the ordinary root Rust T3 suite reads `T3_CHECKED_PROFILE=1` to enable the full section/history profile.
