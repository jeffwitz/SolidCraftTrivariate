# Capability · Construction from stock and tool operations

`solidcraft_columns::Construction::plan` is the shared entry point for
placed SolidCraft timelines. A caller that has already extracted the
terminal edge operations uses `from_operations`. Keep the ordered operands,
including their original feature IDs, until construction succeeds. Candidate
construction never edits the input, inserts a STEP or substitutes a B-rep.

## Selection by geometry

| Predicate | Constructor | Output or limit |
|---|---|---|
| Common signed Cartesian axis | [Placed columns](solidcraft-column-timeline.md) | Preserve local tool order. Apply admitted terminal edge edits before returning to the world frame. |
| Two directions with a clear interior stock section | [Separated sweeps](solidcraft-column-timeline.md#two-separated-sweep-directions) | Build each half and remove the artificial caps by exact trace restrictions. |
| Isolated through cylinders on perpendicular intersecting axes, identical radii | [Exact orthogonal bore partition](../steinmetz.md) | Restore world coordinates from the common primitive rational grid. Carry the original certified incidences and wall ownership. |
| Two perpendicular cylindrical cuts with overlapping projection interiors | [Synchronized sweep difference](transverse-profile-cut.md#crossing-mixed-nurbs-sweeps) | Convert both circles to rational loops. Use the same ordered graph constructor as for the closed spline pair. |
| Two blind perpendicular drills, including intersecting floors | Synchronized intervals on both profiles | Keep both floor planes and both feature identities. Emit regular charts at simple or simultaneous tips. |
| One tilted through drill | Elliptic sleeve | Translate an affine circle between opposite stock faces and join it to the outer rectangle. |
| Two nonparallel through drills with different entrance plane families, at least one tilted | Sections perpendicular to the common normal | Intersect strips in each section. The axes can be skew. Require a certified interior partition. |
| Rectangular native section with a through closed contour and an attached transverse profile | [Native transverse edit](transverse-profile-cut.md) | Reuse the profile events and material partition. The [mixed analysis atlas](mixed-sweep.md) shares events and keeps its own basis and volume representation. |

The last row enters through the existing native sketch API. A timeline
without those sketch operands cannot recreate them. The historical signed
desktop analysis and the current native FieldCraft solver are distinct.
Neither client infers a recipe from a tessellation.

The strict export requests an undisplaced body. FieldCraft can apply its
existing analysis seams in the single frame. A spatial plan already owns
its complete world-space trivariate complex. The public route label and
optional exact fraction `profile_bound_mm` accompany construction. Null
means no synchronized graph bound applies. It makes no statement about
the error of other operations.

## Spatial admission and certification

For crossing drills require rectangular stock and distinct subtractive
operations on one body. In the perpendicular Cartesian case each opening
must be strictly inside its stock end plane. When exactly one drill is
blind, either its floor must clear the through drill's far wall or its
whole end disk must lie inside the through hole. In the second case,
inflate the most distant projected point by the error allowance and
shrink the through radius by the same amount. Compare the sum of squared
offset and squared floor height to the squared remaining radius. Require
strict enclosure in every active Bernstein strip too. No fragment of the
hidden floor belongs to the design boundary. A partial incursion refuses.

Opposite projection extrema in point contact still refuse. Two circular
tools with coincident extrema on the same side open into the same
half-space and use a single projection event. The equal-extent case
continues to use the exact common circle. Axis order and entry side determine a
right-handed frame. Reversing two through commands must not change the
choice of frame. In the through case complement the two removed intervals
and take their product at every station. There is no residual floor.

The exact partition retains its original arithmetic and guard limits.
For the bounded construction use the smaller of APPROX and COLUMN_RELATIVE
times the smaller tool radius. Normalize before graph fitting and invert the
similarity in homogeneous coordinates. Each fitted source coordinate has a
whole-span Bernstein enclosure within half the reported profile bound on
the admitted input. This does **not** bound motion of a near-tangent seam,
a volume error or a stress error. Check complete boundary tiling and exact
oriented trace agreement on the resulting body. Keep geometric construction,
map regularity and analysis admission separate. FieldCraft must additionally
check host agreement, face coverage, Jacobian admissibility and the load
integrals on the actual solve.

### Common coordinates for finished circular sweeps

Start from an exact homogeneous circle identity on each source span.
A positive weight hull and ordered affine abscissae prove monotonicity on
one closed semicircle. At each event verify the endpoints on the actual
source interval, including pinned floor ordinates. Each fitted interval
shares a cubic abscissa across all active boundaries. A least squares
step proposes its two internal controls and the ordinate handles. The
samples do not participate in acceptance.

Let e be APPROX in the normalized frame. The candidate must stay in the
same semicircle, run in the same angular direction and enclose its
squared radius between (R − 2e/5)² and (R + 2e/5)² over every cubic.
Check the radial polynomial and the oriented cross product with its
derivative in Bernstein form over the complete domain. Require increasing
abscissa controls, strictly ordered source parameters, common internal
endpoints, and endpoint distance at most e/20 to the original branch.
Radial projection changes the point by at most 2e/5. Its two endpoint
chords to the target arc are at most e/10 by the triangle inequality.
Align their angles affinely. The correction stays between the endpoint
angles, so on this semicircle its chord is at most e/10. The resulting
surjective correspondence therefore stays within e/2. If the proposal
fails, subdivide or use the existing certified graph construction.

The optional finished profile reserves the allowance for subsequent
dilation as specified in [edge layers](edge-layers.md). Neither the
relative rule nor the free spline admission rules change. The tests use
50 seeded paired-circle fits, reversed control order, a perturbation
that preserves the endpoints, exact slice integrals at shared extrema
and CAD volume checks for two exposed floors and a hidden floor.

### Blind intersections

Orient both cuts from their floor toward the entry. Split the common
projection at both sets of wall extrema and at the roots where either
profile reaches the other cutter's floor. On each open interval require
ordered Bernstein coefficients. Remove the union of the two product
intervals. A wall exists only in front of its own floor. A floor exists
only over its own profile. All remaining interior cuts must have twins.

When one interval closes, split its triangular parameter domain into
three quadrilaterals. Substituting r times width(s)/s cancels the zero
at the tip exactly. When two close together, split the square pyramid
along a diagonal into two tetrahedra. Each vertex receives one chart
from the barycentric subdivision. Continue the base quadrilaterals and
neighboring edge clocks. Coalesce only restrictions of the same two
parent traces with a common affine correspondence. Recheck tiling and
orientation. The original extrusion and analysis-cap rules still apply.

### Oblique through cuts

Read the direction as a vector without assuming unit length. For each
candidate pair of opposite planes, project the complete drill openings.
Use the support of the tilted disk to check both finite tool ends and
the side clearance. For a single drill of slope v, map the unit circle by
r(I + vvᵀ/(1 + √(1 + vᵀv))). Enclose the factor and bound all coefficient
and center rounding. Spokes connect this inner ring to straight stock
edges with matching weights. Reject inverted or singular maps.

For two drills, take sections normal to the cross product of their
directions. In these planes each drill leaves a strip between parallel
lines. Use the existing synchronized circle graphs for strip distances.
Solve the two affine equations at each control, continuing absent strips
by their center line. Close the end slabs on the remaining stock faces.
This requires the entire section grid to stay inside the corresponding
faces, including the extensions of the center lines. No angle list or
choice by feature name is involved.

Check order before and after rounding the projected offset. Combine the
square-root enclosures, center displacement, profile fitting and final
control rounding in the smaller of APPROX and COLUMN_RELATIVE times
the smaller radius. Identical control points round identically, independently
of owner. The nonnegative polynomial basis sums to one, so rounding
within half a grid unit per coordinate moves a point by less than one
grid unit. Stock planes stay exact. Recheck all interfaces and certify
the span Jacobians on the stored nets. Report the profile bound on
`oblique_drill` and `oblique_pair`. This is a geometric bound on the
generating profiles only.

Refuse missing history, unknown operations, unproved enclosures, order
or traces, unresolved tangencies, arithmetic overflow, side breakouts,
tilted blind tools and a tilted pair entering the same plane family.
Verify any [terminal treatment](finish-routing.md) on the restored
complex. FieldCraft refuses unresolved fragments.
The separated-only entry point still requires a separator.

## Material removal by stock layers

Use this fallback only for cuts with axis-aligned tool bounds, after the
existing separated and spatial constructions refuse. A terminal operation
requiring a new profile bound stays on its original route. Never reinterpret
an addition as a cut.

Sweep the tool intervals along each Cartesian stock direction. Between
connected components, place a section strictly inside a positive gap
whenever the existing section encoder admits its midpoint. At a section
every cutter ends strictly before it or begins strictly after it.
Therefore restriction of the ordered difference to each closed slab
uses exactly its local tools. Keep their order, the original face owners,
and the identities of the outer stock faces. Reuse the column or spatial
operator in each occupied slab. The largest inherited profile bound
applies across the disjoint interiors. No new approximation is introduced.

Check every positive-weight control against the slab. Discard both
artificial caps only in a temporary candidate. Intersect their rectangular
regions, map the restrictions with the proper orientation, then validate
coverage, exact traces and orientation before returning. Reject failure
of any layer or interface. Existing map and analysis checks still apply
to the assembled parents. A successful construction is not an IGA verdict.

This is a stock decomposition. It does not wrap a curved tool with
an inset sheet. Intersections without an intact separating section still
require an admitted local constructor. Keep the existing edge and sweep
operators. They supply distinct local maps and none can be retired on
the evidence of this extension.

Run `cargo test --locked --offline --test separated_sweeps removal_layers`
for 50 seeded positions, radii, axial permutations, translations and
scales, checking the exposed owners and representative STEP and analysis
exports. An additional intersecting cut without a free section must not
disappear from the operand.

## Regression gates

* `cargo test --locked --offline --test spatial_tools` includes 50 seeded
  instances per construction, signed axis permutations, scale changes,
  translations, commuted cutters, decimal directions, STEP export, shared
  tips and atomic refusals. Use the `public_` filter for T2.
* The paired FieldCraft checks use ordinary named faces on the two floors
  and cylindrical walls, verify volume by independent cylinder integrals,
  check reaction balance and read the actual analysis controls. Run
  `cargo test -p fieldcraft-engine --lib -- --ignored iga_native_crossing_ iga_native_oblique_`
  in the fork. The T4 gate requires these tests explicitly.
* `cargo test --locked --offline --test tool_intake` exercises the public
  histories, near misses, STEP, owner sets and 50 seeded translated,
  cyclically rotated, scaled, reordered and reversed cylinder pairs.
  T2 checks the named cases. The full Rust suite includes the generator.
* `cargo test --test mixed_sweep through_rounded` checks material with a
  rounded perimeter and a through opening against the original area integral.
* T3 Python rebuilds `mixed_moments` and runs
  `tests/references/verify_crossing_replay.py` against the archived sketches
  and job, discarding the cached body. It checks both historical field spaces,
  both grids, both perimeter variants and equilibrium at full depth. Only
  the original depth has a frozen energy and unknown count.
* T4 runs `cargo test --locked --release --test paired_splines` in
  `tools/column-elasticity` to exercise the native Rust solver directly
  on the sketch pair. End pressure and a fixed opposite end are separate
  from the historical job. The FieldCraft engine runs `iga_native_crossing_through_walls`
  through the real step and face-set commands. A separate slice integral
  supplies the material volume, and the loaded planar area gives the
  expected force. This test is separate from the historical spline replay.

## Blind ends in the analysis copy

A closed cut ending behind the other tool can leave a backing prism
with two curved sides. Its single tensor map is a valid CAD closure.
When the ends of the chord or the two incident curves share a tangent,
the extrusion carries a line of zero Jacobian. The parent solver admits
isolated certified vertices only.

`NativeFeature::prepared_analysis_parents` reconstructs and compares the
original CAD body before preparing a wide analysis copy.
`Spatial::into_analysis_body` uses that same preparation for synchronized
tool histories. The original constructor and strict replay remain available.
The solver's Jacobian and constraint criteria are unchanged.

The optional replacement requires a single polynomial tensor span with
constant weights, two nonlinear section directions, a straight Cartesian
product in the last parameter, and a certified simple-edge classification.
Both end faces must be entirely exposed. Every lateral side must have one
complete incidence on the source side. The neighbor may cover it with a
proper subinterval of its own domain. Embedded edges are excluded.

Split the section across its parameter diagonal. Apply the existing
regular section fan to each side. Its three subcharts split the original
two edges and the diagonal at their clock midpoints. Twin half-chords
and spokes match inside the replacement. Restrict neighboring traces to
the appropriate half of the original interval, respecting swaps and
reversals. Prove each trace equality on the rational nets. Each extrusion
inherits the original exposed end identities. A matching outward boundary
and certified positive orientation on the planar subcharts give unit
coverage by the winding number of the original simple boundary. Check
the entire incidence and span certificates again on the resulting body.
An incompatible clock, storage overflow or incomplete proof refuses the
analysis copy. There is no geometric fitting tolerance for this change.

Run `cargo test --lib analysis_caps` for at least 50 admitted polynomial caps
with changes of scale, translation and axis order, plus non-product
refusals. Keep the elongated parabolas in the seed sequence as refusal
tests whenever their end speed ratio exceeds SECTION_SPEED_RATIO. Changing
their clocks on one side would invalidate the interface. The solver test verifies that the persistent CAD does not
change and that both end loads are selected by original lineage.
