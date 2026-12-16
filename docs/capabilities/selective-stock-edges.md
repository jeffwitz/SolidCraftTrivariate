# Selective native stock edges

Select straight or [curved design edges](#curved-sketch-rims) on one outer end contour or through-hole rim.
In SolidCraft leave “Traiter le contour entier” off. Repeated picks of
the same sketch entity select it once, including all fragments of that
edge produced by the volumetric partition. The option explicitly selects
the full perimeter. Successive SolidCraft picks resolve the original sketch
entities even after trimming. The active assignment of a picked entity
is replaced. Other assignments survive. Equivalent profiles are grouped
by exact size. The native definition stores the resulting groups, not a
chronological click log. Whole-contour edits supersede the entire set.

On a contiguous set of treatments on one cap, replay fillets first.
Equal-radius fillets share a miter. Two distinct radii use the common-depth construction below. Chamfers may differ in size.
For mixed profiles use the actual rational height on the fillet to
intersect the chamfer plane. Its axial extent must cover the fillet
radius except for the synchronized three-edge pair below. These guards
apply across the cap, even for disjoint selections.
Refuse more than two radii, insufficient support, failed Jacobian checks,
partial edits after a full contour and interleaved groups. A refusal
preserves the prior definition and body. Run the same integration test
target with filter `successive_original_stock_edges` for 50 generated
cases with reversed pick order, serialization, replay and STEP export.

Only selected wall regions get treatment lineage. Off-contour supports
may change parameterization. The crossed-pocket path can isolate the same
peripheral band as for a whole contour. A successful edit does
not certify a mechanical space.

The optional sorted nonempty list `entities` on a native_feature_v1
cap_treatment stores sketch IDs, never STEP indices. Absent means the
original whole-contour operation. New readers accept legacy records,
old readers may reject the additional field. Reject unknown or missing
lineage, open or branching outlines, unsupported free ends and attempts
to rebuild this selection as a full section treatment. Persistence
checks the set of treated entities against the reconstructed boundary.

Run `cargo test --profile iter --test transverse_profile_cut selective_perimeters`
for 50 generated rotated, translated and scaled crossed stocks, including
the 14 proper nonempty subsets of four sides, replay and atomic refusal.
For a rectangle, the analytical removal equals selected length times
the integral of the offset minus one integral of its square per selected
corner shared by two selected edges. See the [crossing contract](rectangular-cut-crossing-circular-pocket.md).

## Partial rims with oblique ends

The original sketch entity can span several visible edges. The operator
reads all pieces at the chosen cap and matches their design lineage before
discarding any piece. At a node shared by two straight pieces take inward
material normals `n` and `m`, with arbitrary positive scaling. For a unit
profile offset the common endpoint displacement `D` solves

```text
n · D = selected(n) |n|
m · D = selected(m) |m|
```

The selection flag is zero or one. Both selected gives a miter. A free end
slides along the untouched side, since that side's normal component must
vanish. A reentrant corner and a hole use the same equations with the
material side read from the volume. At a split along a selected straight
line use just its normal displacement. Refuse a transition to a collinear
unselected entity, a missing or branching endpoint, or a curved junction
outside the classes below. Every affected straight span must keep positive
projected length at maximum offset. Projected length varies affinely in
the offset. All previous local Jacobian and interface checks still apply.

Rational unit normals give exact motions after input quantization. An
unselected sloping side only contributes a homogeneous equation. Its
length never needs approximation. For a selected straight side with
irrational length, scale its normal by its largest absolute component.
Bound the length by a dyadic square-root enclosure, use its midpoint and
apply the absolute inverse of the two-row system to the interval radii.
The sum of the two component bounds controls Euclidean error. The split
case uses the normal projection instead. Use one precision for the entire
selection, so both endpoints and all fragments use identical distances.
Linear interpolation between the endpoint directions and multiplication
by an offset in `[0, width]` make the maximum endpoint error times width
a bound on the whole treatment surface. Require this to fit `APPROX`
and record `enclosed_line_normal` and the bound on affected regions.
Exhausted precision or coefficient capacity is a refusal. Mixed profiles
involving this approximation on the same cap remain unsupported.

The opening of a polygonal through cut is eligible when its wall has
native through-wall lineage. Blind-pocket floors, transverse openings,
the three-edge corner net and full-contour offsets retain their own
contracts. A selected group cannot fall back to a full contour.

### Reproduce the host sweep

Use a fresh persistent workspace, SolidCraft CLI 0.63, the WASM Rust target
and `wasm-tools`. The plugin build script replaces its staging and package
directories inside this workspace.

```sh
mkdir -p "$HOME/solidcraft-artifacts"
work=$(mktemp -d "$HOME/solidcraft-artifacts/individual-edges.XXXXXXXX")
scripts/headless_plugin/build.sh "$work"
python3 scripts/headless_plugin/empty_document.py "$work/empty.sc"
python3 scripts/headless_plugin/individual_edges.py "$work"
cargo test --profile iter --locked --offline --test section_patches oblique_cap -- --include-ignored
```

Each document starts with a fully fixed sketch. The host returns the
edge indices after extrusion. The sweep reopens the untreated part for
each independent selection and checks closure, measured volume, the
stored revision digest and the exact set of treated sketch IDs. It writes
one row per pick to `edge-picks.jsonl` and exits unsuccessfully on any
failure. Optional case names after the workspace restrict the sweep.
For a straight side of length L, intersect its parallel at distance d
with both adjacent lines. The change in length is linear in d, giving a
swept area of `L d + slope d²/2`. Integrating the two terms over the
meridian gives an independent volume check for a chamfer or a circular
round. The Rust suite also checks replay, map classification, transforms
and atomic refusals.


## Curved sketch rims

On a native section extrusion pick one visible rim segment, at either end.
The kernel reads free extrusion spans, material side, boundary lineage and
the contour plane. The sketch adapter translates counterclockwise arcs
of one to three quarter turns into exact rational quadrants on the input
grid. A full circle has its own sketch entity. Other sweeps are refused.
A four-sided curved section without holes may be tried as an uncut Coons
patch in the last otherwise redundant ring variant. This avoids forcing
a partition ray through a concave arc. Orientation, coverage, interface
and Jacobian checks still decide whether the volume is admitted.

### Where a pick ends

* Each visible fragment resolves to its sketch entity. On the connected
  contour, two pieces continue smoothly if their inward normal vectors
  have zero cross product and strictly positive dot product. Test exact
  endpoint derivatives before any rounding for an offset fit.
* The default **Tangent chain** follows this relation transitively. With
  the option off, expansion is limited to smooth pieces of the same
  authored curve, including its numbered spans from the sketch adapter.
  An arc tangent to an independent line cannot stop abruptly there.
  Pick both, or enable the chain. Crossed stock and separately attached
  cuts keep their own selection contracts.
* Store the resolved set of IDs. A whole loop is authorized by the
  whole-contour option or complete coverage. A failed partial edit has
  no retry on the entire loop. A re-opened document uses the same native
  history and existing cap operation.
* At a free end the adjacent straight wall must contain the entire
  motion. An arc therefore meets a radial wall. On a polynomial curve
  meeting the wall orthogonally, project the rounded end direction
  onto the exact normal line before the existing Bernstein offset fit.
  This keeps the wall fixed. At a smooth join share one motion, using
  the exact straight or concentric direction when available.

At offset d a circle with centre c and radius R maps each point p to
`c + (1 ± d/R)(p-c)`. The sign comes from the material side, so an
external radius shrinks and a circular opening expands. The construction
is exact on quantized inputs for rational centres and radii. Polynomial
curves use `certified_normal_fit` over the entire span. A projected
endpoint that cannot meet that certificate is refused.

### Oblique stops on two parallel walls

A second construction covers a quadratic graph between two such walls.
Use a rational orthonormal frame with x normal to the walls and positive
y pointing into the material. Require affine x and equal weights on every
selected span. Check that the coefficients of `f(x)=c+b x+k x²/2` agree
exactly across all of them. Preserve x, including at the stops. The
target is the normal offset of the continued parabola clipped by the two
original walls. Comparing at the same curve parameter would move the ends
off their walls.

For a fixed x write p = f′(u). The exact height g at offset d satisfies

```text
x = u - d p / sqrt(1+p²)
g(x,d) = f(u) + d / sqrt(1+p²)
```

With a the maximum offset and M = |k|, require a M < 1. The first
equation has derivative at least 1−a M with respect to u and therefore a
unique inverse. Differentiating at fixed x gives
`g_d = sqrt(1+p²)`. If S bounds the slope on the selected span union,
then |u−x| ≤ d gives |p| ≤ T = S+a M. Hence

```text
|g_dd| ≤ M T² / ((1+T²)(1−a M)).
```

Use the shared polynomial displacement
`d (1+z/2−z²/8+z³/16)` in y, with z = f′(x)². Taylor's theorem bounds
the square-root remainder by 5 z⁴/128 for nonnegative z. The combined
position error at every x and every d from zero to a is at most

```text
a (5 S⁸/128 + a M T² / (2 (1+T²)(1−a M))).
```

The exact rational test compares this bound to `APPROX`. Record
`certified_graph_offset` on the treated regions. The bound concerns
surface position at equal x and height. It makes no claim on curvature.
Reject a failed bound, disagreement of graphs, insufficient clearance,
coefficient overflow or an uncertified cell. The native contact-rail
contract applies to fillets. A certified span plan is checked separately
in tests. No mechanical solve is implied.

### Reproduce the curved sweep

Prepare the isolated workspace as above, then run

```sh
python3 scripts/headless_plugin/curved_edges.py "$work"
cargo test --profile iter --locked --offline --test section_patches curve_cap:: -- --include-ignored
```

The API sweep constructs nine fixed sketches and tries both operations
at 0.5 mm on each visible curved fragment on both caps. It checks the
native digest, selected IDs, shell closure and volume. One result of each
type per sketch is saved and re-opened. For a curve of length L and
signed turn A, the parallel strip has area `L d − A d²/2`. The two
integrals of d and d² over the axial profile are analytic. For the
parabola invert the exact normal offset numerically and integrate between
the fixed walls instead. The regression suite also includes 60 seeded
cases, rotations, translations, scale changes, definition replay and
byte-identical refusals. Uncertified stops on curved neighbours, abrupt
terminations on tangent runs and arbitrary intersections remain outside
this contract.

On revision `e03a39b2`, plugin 0.6.24 and SolidCraft CLI 0.63.0,
50 visible curved fragments gave 100 accepted edits with the expected
lineage and volume. The nine sketches comprise a sector, an annular
sector, two ways to draw a half disk, a tangent corner, an inflected
spline, a parabolic arch and circular and spline openings. The driver
saves 18 treated documents in addition to the nine extrusions. These
are regression checks for the stated inputs.

## Two round sizes

Replay the smaller radius r first. On the common strip, affine depth d
maps to H = d² / (r (1+(1-d/r)²)), the exact smaller circle height law.
For d between r and R use H=d. The larger round is a certified profile
fit, recorded on its treatment regions. A piecewise cubic Hermite
candidate x approximates sqrt(H(2R-H)). Check monotone Bernstein rows,
endpoint contacts and both signs of the cleared polynomial inequality
|x²-H(2R-H)| <= APPROX x. Since x is nonnegative, the offset error
at equal physical height is at most APPROX, including the shared zero.
This bounds the meridian, not arbitrary extrapolations of the joint.
Both wall patches use one corner trace. The join can have a crease.
Only straight stock selections with orthogonal transitions qualify.
Reject extra radii, incompatible gauges, insufficient depth, unresolved
bounds after six bisections, integer overflow and inconclusive Jacobians.
Contact rails follow the existing singular-set contract. Mechanical
admissibility is separate. Test `unequal_stock_rounds` exercises 50
seeded pairs with both pick orders, scales, translations and replay.

## Three original edges at a vertex

SolidCraft 0.63 with plugin 0.6.26. On a section extrusion select a
longitudinal edge and one or both incident end edges, or apply the three
operations successively. Leave whole-contour off. The two end edges must
share a cap. A generated profile no longer extends a tangent pick onto
the next design rail. In **Historique**, the longitudinal dimension is
labelled **Z**. The others show the cap sign and sketch identity. Editing
one member of an equal-size group splits the assignment and replays its
neighbours. Rejoining identical assignments is allowed. Only the original
section step and cap operations are stored.

The admissible corner has two straight section rails with independent
rational unit normals. The section planner must construct and certify
the longitudinal round or bevel and the resulting cap supports. To find the
generated profile, read its recorded `between` pair from that history. It
can span several parents or knots. For each end treatment solve

```text
n1 · D = selected(rail 1)
n2 · D = selected(rail 2).
```

Every horizontal cross-section carries the original longitudinal profile
translated by the sum of these vectors times their respective physical
insets. For each homogeneous control this adds W times the displacement.
The two contact points thus lie on the two prescribed offset lines.
The tangent of a round in the section is preserved. Its tangent plane
along either regular seam agrees with the adjoining surface because
the contact curve is shared. A bevel retains its intentional crease.
This is a constant section swept along a moving corner. Even for three
equal radii it is distinct from a spherical corner. The separate
crossed-stock octant and the experimental pyramid tip retain their own
constructions.

A free knot on an untouched line may slide tangentially past a short
fragment of the **same** original rail. It does not impose another
fillet contact height. Reject a design endpoint collision, a nonincident
pick, a missing or ambiguous connector, inadequate clearance, a failed
integer representation or an inconclusive map certificate. Recheck the
actual span Jacobians, including earlier contact rails, with the same
boundary singularity rules. The integer recovery below is available to
all cap builds. Mechanical admission is a separate check. No surface
model participates in construction.


When the axial setback of a bevel is less than the other rail's
radius, their meeting height can require an irrational round parameter.
With an existing longitudinal connector and one end rail per treatment,
use the smaller depth as the common strip in the two-radius construction
above. The meridian fit has the same Bernstein error check. The bevel
meets that strip at its exact height and remains planar. Without the
connector, the original guard on this intermediate edit still applies.

Run `cargo test --profile iter --test three_incident_edges` for 52 seeded
placements, sizes, operations and pick orders on both ends, 24 acute
and obtuse joints on trapezoids, the short bevel, revision replay, grouped
dimension change and refusals. The oblique check projects the measured
displacement of the connector onto both original wall normals and
compares each result to its own specified setback in exact arithmetic.
After the workspace preparation above, run
`python3 scripts/headless_plugin/three_edges.py WORKSPACE`. It creates a
sketch, picks actual SolidCraft edges in all six orders for a mixed
joint and checks the closed volume against the section integral.
The grouped selections exercise both tools and an independent resize
after reopening. With rectangular dimensions L, W, H and insets x(z),
y(z), the section area is (L − x)(W − y) less the constant area removed
by the translated vertical profile. This checks the overlap term
independently of the control nets.

## Integer budget during cap replay

The `compact_meridians_follow_both_arcs_and_restrict_exactly` unit
test generates 52 oriented profiles with varying radii and checks both
traversal directions, circular offsets, restrictions and rejection
of a missing break. The `unequal_end_rounds_keep_both_treated_openings`
regression starts from a section with a tangent exterior arc, a circular
hole and a cubic spline hole. Add a front fillet of 0.25 or 1 mm next
to the existing 0.5 mm round. Replay the two opening treatments,
validate the interfaces and check that an oversized edit is atomic.
Resize through the neighbouring radius in both directions. Compare the
resulting native body with a direct construction and look up the rail
again by its original sketch identity. The separate regression
`adjacent_rounds_replay_spline_directions_in_the_same_gauge` covers
0.3, 0.4, 0.6 and 1.25 mm. All four still overflowed after fitting
only the meridian. Run `cargo test --profile iter --test three_incident_edges`
and `cargo test --profile iter --test transverse_profile_cut unequal_stock_rounds`.

The unit of storage is a whole tensor product net. Multiplying one
control by a scalar would change its relative weight. Instead, first
clear all denominators and divide by the common integer factor. Keep
that exact result whenever it fits. On overflow, distinguish four
kinds of coefficients.

1. **Free interior.** Take the primitive gauge of the protected
   coordinates and *all* weights. The protected set includes all six
   traces of the active strip and every control of the other spans.
   For an interior numerator X with weight W, try the nearest integer
   within W APPROX / 2. Otherwise use the shared continued-fraction
   routine to find the smallest denominator in that closed interval.
   Round to the nearest numerator at that denominator. Repack the
   entire net together. With unchanged relative weights the displacement
   of the map is a convex combination of the control displacements.
   Its norm is at most sqrt(3) APPROX / 2. The boundary stays exact.
2. **Already fitted polynomial normals.** If the free interior cannot
   rescue a net, work in the elevated section gauge. Compact only the
   intermediate direction controls, preserving both endpoints. Apply
   the original full-interval Bernstein inequalities again against the
   ideal unit normal with bound APPROX divided by the requested offset.
   This replaces the previous fit within the same bound. The two
   approximation errors are never added.
3. **Nodes shared by fitted curves.** For a complete all-polynomial
   contour, one restart places the common directions on the grid
   with denominator ceil(2 / eps), where eps is APPROX divided by
   the physical offset. This is the smallest positive integer giving
   spacing at most eps / 2. Rounding the denominator up to a power of
   two can inflate the common integer factor needed to store the net.
   The same node is used on every incident piece. Fit and certify the whole
   contour again. Exact lines, conics, partial selections and turn
   corrections are excluded from this node restart.
   If that contour still overflows, try the next dyadic grid meeting
   the same spacing bound for its shared nodes. For a fitted span
   whose stored net still overflows, use that same grid for its
   elevated interior normal controls and recheck the complete normal
   polynomial. Each attempt starts from the original contour.
4. **Shared profile of unequal end rounds.** When two orthogonal straight
   selections need different radii, retry the whole shared strip on integer
   overflow. Keep the smaller circle's weight Q and height numerator D=QH.
   Instead of multiplying a cubic by Q, interpolate a cubic numerator
   X directly for Q sqrt(H(2R-H)). Use one dyadic lattice for X and its
   derivative scaled by R. At the inner break the two depth speeds are 2
   and 1, so round the common physical slope before restoring those speeds.
   Preserve the endpoint contacts. Prove monotonicity of X/Q from the
   oriented derivative numerator and check both Bernstein inequalities
   |X² − D(2RQ − D)| ≤ APPROX XQ over every segment. A neighbouring
   parent with an extra axial knot takes an exact restriction of that same
   rational profile. This leaves more integer headroom when a later
   treatment of a different opening uses the same parent.

The full cell proof uses the shared exact tensor Jacobian. Expand the
homogeneous map into powers by integer Pascal differences, differentiate
and multiply sparse minors, then undo the change of basis at the full
determinant degree. Positive binomial factors preserve signs for the
first support test. Clear them before any subdivision or witness check.
The rational permutation determinant provides a coefficient-level oracle.

All paths rerun the span certificates on the actual stored net.
Unrepresentable protected controls, unproved offsets and unproved
Jacobians still refuse atomically. No change to the input quantum,
integer storage, nominal sizes or approximation tolerance.

Run `cargo test --lib interior_retry_preserves_weights_traces_and_other_spans`
for 52 generated overflow nets, transformed placements and a protected
trace refusal for each. The `three_incident_edges` integration target
reconstructs the perforated sketch with its earlier end treatments,
then checks native replay after a longitudinal round or bevel.

## Orthogonal exterior junction

On the isolated perimeter of a crossed stock, select the vertical edge
alone or together with both adjacent design edges on one end cap.
Leave whole-contour selection off. The plugin verifies the vertical pick
and matches the two wall identities against the cap selection.
The native stock_junction edit stores the sorted sketch entities, wall,
cap, scope and operation. Replay resolves the shared vertex again.

Require two straight, untrimmed bilinear perimeter bands, perpendicular
inward directions and positive clearance beyond the radius or equal
setback. Retain the cap construction's interior radial rows and the
opposite seam of each band. Two rational circular arcs meet on the
vertical round. Their radius follows the end meridian down to zero,
giving a spherical octant. Linear profiles give a planar bevel closure.
Exact on quantized inputs. Require certified span orientation allowing
the declared cap contact rail, exact interface agreement and shell
validation. Mechanical admissibility is separate. Refuse ambiguous,
incomplete mixed picks, incompatible bands or failed certificates.
The generated three_incident_stock_edges suite covers 50 crossed
histories including replay, split STEP and transactional refusals.
