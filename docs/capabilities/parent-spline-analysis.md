# Mixed-degree elasticity on native tensor parents

Capability · Optional Rust API in `column_elasticity::parents`.
The original column and desktop solvers keep their existing contracts.

## Input and refusal boundary

The caller supplies an audited `WideNurbsBody` with valid, injective material
coverage, positive weights, unit parameter cubes and degrees one to eight.
The body carries its own oriented, affine, separable interface maps. Its
parents may have different degrees, knot vectors and rational weights.
No extrusion test, global vertical axis, CAD feature family or coordinate
search establishes connectivity. All selected boundary records belong to
that exact immutable revision. The caller must renew selections after an edit.

Use millimetres, one isotropic linear elastic material, positive finite
Young's modulus in MPa, Poisson ratio in (-1, 0.5), Cartesian translation constraints
and surface, body or displacement loading as described below.
Positive pressure acts inward. Rectangular portions of a parent face may
be selected separately. The single-pressure entry point remains available.

Refuse invalid inputs, unrestrained connected components, embedded edges,
unproved regularity outside the certified vertices and exterior rails, collapsed numerical knots, exhausted grid
or matrix budgets, nonpositive sampled determinants, failed factorization,
poor residual or failed equilibrium. The shared closed-span Bernstein
certificate promotes signed 128-bit extracted controls to arbitrary precision.
A singular chart needs a separate analysis qualification. Structural and
determinant checks alone do not prove global injectivity. No silent fallback.

## Construction

1. Preserve one field lattice per design parent. Elevate homogeneous
   controls exactly to at least degree three on each axis, increasing native knot multiplicities
   by the degree change. Preserve native continuity. Subdivide by the
   longest control polygon in each direction and the requested spacing.
   This spacing is a sizing heuristic. A new simple interior knot gives at least C²
   in that parameter. A partial clamp can require a knot of multiplicity equal to the axis degree at its
   boundary. Adjacent selected regions do not introduce a support break.
2. Grade from support edges and into immediately incident neighbors by
   successive quarter steps. Include both orthogonal contacts and contacts
   on the same side as the fixed face sharing an interval of positive
   length. A single shared point does not qualify. Depth zero disables
   grading. Each oriented interface exchanges the original analysis marks
   once. Only support stations and their grading traverse a second
   interface. Use separate immutable frontiers so a coincident imported
   station retains its origin, independent of interface order. A support
   break is full multiplicity on its own parent. Importing it elsewhere introduces a
   simple station without lowering any existing multiplicity. The field can
   remain nonmatching. Budget up to 128 basic divisions and 128 internal
   knot locations per direction and the shared tensor control limit.
3. For each partial interface work on the union of the two knot partitions
   in its own normalized coordinates. For the two rational displacement
   traces A/W and B/V require AV − BW = 0. After orienting each
   common rectangle the degree in a direction is at most the sum p+q
   of the participating degrees along that direction. Use p+q+1 rational
   stations per direction to prove the polynomial identities by unisolvence.
   The comparison grid introduces no independent solution coefficients.
   When both face weight arrays separate as outer products, each paired
   univariate rational evaluation row lies in the span of its exact row
   basis. Taking tensor products of those two row bases therefore enforces
   the same equations. Otherwise keep the complete comparison grid.
4. Eliminate the scalar equations in exact rationals. A zero displacement
   trace on an open knot rectangle fixes every active numerator coefficient
   by local independence. Prescribe each independent support translation
   and keep its equilibrium row for reaction recovery.
   Use each component’s transformation on both sides of stiffness
   and its transpose on loads. The free trace space is the intersection on the two sides. It
   contains affine physical fields before clamping, but can be restrictive
   if knots or weights disagree. Shared values give C⁰ across parents.
   Derivatives and tractions may still jump.
5. Assemble directly in binary64 on knot spans with the full physical
   Jacobian. Integrate pressure using the signed cofactor and clip the
   integration intervals to the selected face regions. Use the existing
   sparse Cholesky solver. No design edits, auxiliary analysis blocks,
   mortar unknowns, penalty terms or geometric tolerances are introduced.
   Floating point quadrature, conversion and conditioning remain separate
   sources of error. The accepted Gauss order range is 4 through 12.
   Assembly uses at least one more point than the largest axis degree.
   Use 8 for the regression suite. At order 4 the unequal-weight control
   failed its energy check, and at order 6 it still failed a stress check.
   Order 8 is not a universal bound.

## Field and replay

`solve` returns the free equation count, strain energy, resultants, volume,
residual, per-parent axis degrees, analysis knots, rational controls and displacement coefficients.
`Field::sample` returns position, displacement and the full stress tensor at
a parent and parameter triple. Interior knot evaluation uses the right
limit. At the upper endpoint it uses the left limit. Query incident
parents separately. No stress averaging or peak clipping is applied.

From the repository root, build and run the standalone companion.

```sh
tool=tools/column-elasticity
cargo test --locked --offline --release --manifest-path "$tool/Cargo.toml"
cargo build --locked --offline --release --manifest-path "$tool/Cargo.toml" --example parent_field
exe="${CARGO_TARGET_DIR:-$tool/target}/release/examples/parent_field"
"$exe" "$body"
"$exe" "$body" "$fixed" "$loaded" "$pressure" "$young" "$nu" "$spacing" "$depth" "$order"
```

With a body path alone the executable lists parents and boundary regions.
Pass comma-separated zero-based region indices for each condition. Append
any number of `parent u v w` probe groups. Choose the IDs from that listing.
See the [compact floor construction](compact-floor-round.md) for a sample
geometry. For its published R1 revision the left curved wall uses regions
54 and 55, the positive X face uses region 40 and the loaded corner is the
origin of parent 20. These are replay inputs only.

## Checks and limitations

Seed 20261227 generates 50 stepped pairs in two rotated, scaled and translated
frames. Independent uniaxial compression checks energy, reactions, displacement
and stress, including swapped and reversed partial interfaces. Additional
tests use a rotation out of the plane, nonseparable weights, artificial
face seams, a released subface and nonaffine paired probes. Check malformed
maps and unsupported loads without editing the body.

The public integration test reads the existing closed-arc corpus manifest.
Only histories admitted by the source builder reach the solve. Check
compression against the recorded volumes and the analytical stress on
every parent. A second test compares pressure on a complete curved round
to its projected area and repeats after a rigid motion and rescaling.
These engineering checks establish neither convergence at a clamp endpoint
nor a general cost advantage. Spatially varying loads, general singular maps and automatic error
estimation remain outside this path.

## Prescribed components

`solve_prescribed` adds a list of three optional constant translations in
mm per group in study order. Free components retain their trace. Cartesian
symmetry and frictionless axis planes use a single zero normal component.
Frame validation belongs to the host. A driven support can supply all work.
Only fully prescribed faces exclude overlapping loads. Prescribed values
must be finite and compatible on every common trace. Their exact binary64
values enter the rational dependency equations. No penalty or tolerance
is used. The rank of the homogeneous control traces of the six rigid
motions must be six on each face-connected component before assembly.

Reduce one system per distinct component mask. A change of mask or
prescription across a split side retains its knot. Reactions and strain
energy include prescribed work. Padding in vector storage is excluded from
the scalar equation count. `component_rows` exposes three rows per control.
The original `reduction` is available only for identical rows.

The independent regression uses 50 seeded stepped bars at two scales and
orientations with imposed extension and free Poisson contraction, plus
inconsistent, under-restrained and partially loaded controls. Run
`cargo test --locked --lib tests_load_sets` in tools/column-elasticity.

## Multiple supports and loads

`solve_study` takes one `Study` on the same audited body and field space.
Group fixed regions by support face. Refuse missing, empty, overlapping
or out-of-range supports, loads on fixed regions, empty surface sets,
zero or nonfinite surface data, nonfinite body forces and an unloaded
study. Different surface loads can share regions. Body force alone is
sufficient. The existing positive work, residual and force balance
requirements still apply, including the relative 1e-8 limits. A vanishing
resultant need not mean zero work.

Use the union of supports for knot planning. For multiple supports
impose exact interface identities first. Eliminate independent clamp
equations in input order against a separate prescribed translation for
each group. A row reduced to prescribed slots alone is redundant at zero
displacement. In particular a shared coefficient is held only once.
The corresponding rows of K u − f give reactions in group order.
This discrete assignment on shared traces is conventional. Individual
reactions can depend on that order. Their sum and the field do not.
A single group retains the original elimination order.

On each selected boundary record integrate the scalar and outward vector
area against every active rational basis function on the clipped analysis
spans. Contract the vector weights with negative pressure (MPa), or
multiply the scalar weights by a global traction (MPa). A total force
(N) multiplies the same scalar weights divided by their sum over that
selection only. Accumulate the force and its moment about the origin
before trace reduction using the physical control points. Integrate a
constant body force (N/mm³) against the volume basis with the stiffness
quadrature, including the transformed rule at simple vertex zeros.
All contributions use the same trace transformation and one solve.
No change to the CAD, map or singularity contract.

In the FieldCraft fork compare force and moment for each named load to
the unrefined parent measures before accepting the field. Check the
assembled total including density times acceleration times solved volume.
Keep the host area and orientation checks for every selected face.
No support moments or local stress qualification.

Run the named tests from the repository root.

```sh
cargo test --locked --offline --manifest-path tools/column-elasticity/Cargo.toml --lib tests_load_sets:: -- --skip generated
```

The doubly restrained bar has a quadratic solution. The stepped solid
checks independent load moments, force, volume and reactions in two
frames. The separate generator uses seed 20261228 and 50 dimension
triples with rotation, scaling and translation for full qualification.

## Nonaffine clamp regression

Run the parent_public test clamp_above_a_free_floor. Use the sharp slot
from its existing public timeline, support regions 54 and 55, 1 MPa on
region 40, 70 000 MPa, Poisson ratio 0.33, spacing 12 mm, grading depth
three and order eight. The supplied independent Tet10 check gives 0.392156
N mm. The prior column calculation gives 0.394044 N mm. Require the supplied
0.392 to 0.395 N mm energy window, the loaded corner displacement check and
force balance. An affine compression test alone missed this overconstraint.
This is a regression window, not a bound on the exact solution.

## Isolated simple map zeros

Use the strict closed Bernstein test first. An exception requires a single
zero corner on that extracted span, strict positivity everywhere else and
positive adjacent coefficients on all three inward edges. A line of zeros requires the
separate extrusion test below. A vanishing first derivative or an
inconclusive test on a candidate isolated point refuses this profile.
Retain the exact parent coordinates and one-sided domain. Boundary witnesses
evaluate positions and cofactors without dividing by the determinant.

In inward coordinates the determinant is comparable to the maximum
coordinate r near zero, by Taylor expansion and positive finite weights.
The cofactor matrix and parametric basis derivatives are bounded, hence
physical gradients are O(1/r). Stiffness density including the determinant
is O(1/r). On the incident analysis span split the cube into three pyramids
by largest inward coordinate. Each Duffy substitution (r, rs, rt), cyclically
permuted and reflected as needed, contributes r squared. The resulting
integrand is O(r), so the energy is finite. Integrate with interior Gauss
points. This argument assumes a valid body and does not establish a finite
stress at the vertex. Exclude direct stress queries at the declared point.

The transformed element and all other spans of a parent with a certified
simple vertex use order 12 or the requested order, whichever is larger.
Only direct neighbours on its original interfaces receive a floor of
10. The extra integration has no effect on the knots, field degree,
constraints or partition. The same per-parent orders govern the geometric
audit, loads and solve. Singularities outside this profile remain refused.

The isolated_vertex_bulk_rule regression checks resultant, equilibrium,
volume and energy under an order change on a fixed space. The hydrostatic
regression uses pressure on the complete free skin with independent
normal supports on three mutually perpendicular symmetry planes. The
affine solution has constant stress minus the pressure times the identity.
Check coefficients and all stress components along seven inward directions
near each vertex. Sampling the excluded vertex must still fail. Fifty
seeded changes of frame, scale and requested order check locality.
Neither test establishes mesh convergence or peak stress under other loads.

## Host use on sharp and finished parents

The parent geometry query builds a degree-elevated copy of each original
span using shared spline operations. Integrate volume, boundary area,
oriented area and first moments on the restricted domains before assembly.
The host checks these values against the active design and the selected
face. Witnesses on every contributing span test oriented proximity and
bounds. This numerical agreement check does not certify CAD identity.
Queries use the positive-weight control hulls followed by bounded Newton
iteration in each possible span. The smallest accepted physical residual
wins. Outside queries return no value. A point on a shared side can have
different stresses on either side. The host shows one evaluated limit.

The optional FieldCraft adapter resolves every active prescribed face and
each named surface load on the native route. The solver consumes the
resolved region sets, including split walls. Carry vertical
seam stations in the original contour parameter from the sharp history to
a temporary analysis copy after the round. The existing support perimeter
algorithm inserts full-multiplicity knots at the ends of the prescription,
then extra tangential and normal knots when grading is requested. CAD
parents, face IDs and knot vectors are never overwritten.

For other curved seams the paired adapter first attempts to resolve
whole windows. On a failed face check, use only connected common edges
of different host tags with the same operation owner. Pull boundary
witnesses back to each candidate exposed span in the original parent.
The two-dimensional Gauss–Newton projection is bounded by the local
parameter box. It proposes a split only for distinct points with one
constant tangent coordinate, strictly inside the window. Keep the
station on a 48-bit dyadic grid. This resolution serves analysis
indexing, never model quantisation. Diagonal, ambiguous or isolated
point witnesses cannot establish a cut. Form the tensor product of the
two ordered station lists, refusing more than 2^18 additional windows
before committing a replacement. Preserve all parents and interfaces.
Recheck orientation, area, vector area and first moment for every
selected named face. A failed check after this attempt refuses the solve.
The support solver inserts the required knots, while pressures integrate
over the selected patches. There is no kinematic or pressure load on
the unselected remainder. Exercise `parent_seams_in_both_tangents_are_local_and_verified`
and the paired engine's curved-face seam test.

In the paired fork, a transverse or spatial construction, a terminal
edge edit or an explicit native grading preset selects this solver.
Sharp vertical column settings keep their existing discretization. The adapter replays active terminal
[fillets and chamfers](compact-floor-round.md) before applying support
marks. The result gives the volume solver and one-sided singular
vertices. Rebuild and replay the stored-step regressions in the fork
from a clean sibling checkout. A fresh directory is required.

```sh
scripts/build-iga.sh
python3 scripts/check-rounded-iga.py target/debug/fieldcraft-cli demo-junctions --junctions --make-from ../SolidCraftTrivariate
```

## Refinement at the boundary of surface loads

`solve_targeted` accepts the same body, problem and displacement
prescriptions as `solve_graded`. `Grading::Supports` preserves the old
quarter-step policies. `Grading::SurfaceLoads` uses each pressure,
traction or distributed force selection as a sheet of exterior records.
It requires a positive depth in the existing range and at least one
surface load. A body force may accompany those loads.

Use the same incidence test for both targets. Remove complete internal
record edges and verified continuations on a common Cartesian plane.
Mark the end parameters, the normal direction of the selected side
and the participating neighbour directions. Include the last ones
only when the actual traces share an edge. On curved surfaces an
unproved continuation keeps the extra knots. Distinct loads may
overlap. Their marks form a union, their resultants still add.

Keep mandatory prescription breaks even when the target is the load.
Insert the loaded edges at full multiplicity in the field and halve
adjacent knot intervals towards those marks. The two-level setting uses
the midpoint and quarter point. A duplicate target gives one station.
Transfer these local stations through the existing two-interface
stencil. Preserve the CAD net and the uniform policy, assembly and
quadrature. There is no new geometric tolerance. A pressure jump can
have an unbounded point stress. This option is not a stress error bound.

The paired host offers `native_loads` explicitly. The older upper
shoulder setting on vertical columns is unchanged. Check 50 seeded
dimensions and their rotated, translated and scaled copies on reversed
partial contacts. Compare pressure, traction and total force to
analytical compression, inspect knot positions, retain a partial
support and reject gravity alone or zero grading depth without mutation.

## Mixed-degree regression

Retain native degrees four through eight in the field, CAD probes, contact
multiplicities, oriented trace reduction, pressure and bulk integration.
Never project a high-degree parent into a purely cubic geometry. Query
`Field::degrees()` in the same order as the coefficient and knot arrays.
Only directions below three are elevated to cubic. The native face audit
and bulk solve use at least one more Gauss point per axis than the highest
field degree on that parent. `Field::quadrature_orders()` reports these
orders in parent order. Degree eight therefore uses at least nine without
raising the rule on any neighbour. This lower bound
does not establish integration accuracy for rational maps. Degree above
eight refuses before assembly. The older cubic route is unchanged.

The degree-eight regression uses 50 seeded pairs with different dimensions,
orientations, interface maps and degree on opposite sides. It checks the
analytical compression, work and stress, the retained degree and the
unchanged body. A ninth-degree parent must fail the audit and solve. A
rational contact surface can have a lower-degree representation than a
volume extension, so availability of a higher degree is never a request
to elevate an entire design.

A separate body-force check elevates one, two or three directions to
degree eight in a single span. The second version also changes the
rational coordinate in a transverse direction. With a fixed lower
face, zero Poisson ratio, pressure p and downward volume force density
b, the axial stress is `-p-b(H-z)`. Integration gives the quadratic
displacement and the stored energy. Check the resultant, the numerical
exterior peak and all nine components at each point of a seven-by-seven-
by-seven lattice, including the boundary.

Run the named tests from tools/column-elasticity.

```sh
cargo test --release --locked --offline --lib tests_parent:: -- --skip generated
cargo test --release --locked --offline --test rolling_pressure
```

The mixed pair checks volume, work and stress with different weights,
including scale, translation and rotation. An exploratory order-six
run failed the stress assertion. The existing order-eight rule passed.
The separate generated test defines 50 cases with seed 20261228. The
curved pressure oracle uses the area of a spherical octant and its
three quarter-disk projections. Only the corner is pressurized.
In named smoke checks the sphere, torus, cone, two affine-radius
recesses and a cubic moving frame each solved at orders seven and
nine. This checks execution and force balance. It cannot certify local
stress accuracy, stiffness convergence or design equivalence.

## Rational contacts in the native parent space

After the bounded exchange in step 2, compare the two **native**
denominators on every oriented interface, including partial faces.
For a fixed transverse parameter, a constant ratio along the other
direction is equivalent to the vanishing cross product with its value
at the start of the row. The same test applies to columns. Partition
the unit square at both sides' normalized native knots. On each rectangle
the cross product has degree at most the sum of the two degrees in each
direction. Evaluate at one more distinct rational station than that
degree on each axis. Positivity of the audited weights permits division.
This detects interior dependence even when the four rails agree.

In a direction with nonconstant ratio raise both multiplicities to at
least two at existing, shared, strictly interior field knots. Preserve
support breaks, unmatched stations and CAD controls. Introduce no new
station, field variable on the interface, penalty or propagation pass.
Step 3 still enforces the full rational identity. The enrichment can
relieve locking without guaranteeing convergence on every contact.
Existing degree, regularity, integration and control budgets still apply.

Run `cargo test --release --locked --offline --manifest-path tools/column-elasticity/Cargo.toml --lib --test parent_public`.
The exact tests cover 50 denominator pairs including swapped axes,
reflections, partial intervals, constant gauges and an interior bubble.
The nonaffine bore-clamp regression uses a separate review input and
checks the review energy interval, reaction and unchanged body. This
is a regression threshold, not a local stress qualification.

## Selection transfer on native parents

Capability. Build a sparse correspondence per solved revision. The host
maps the selected B-rep face identity to verified native boundary records.
Each record has a parent, side and two exact parameter intervals. Never
infer an owner from display nodes. A face can own several records and a
parent side can carry records for distinct faces.

After support grading, elevation and knot insertion, intersect the two
intervals with positive knot spans using rational comparisons. A span
touching the selection only on its boundary contributes no area. Store
the first tensor index of every incident element. For an open knot
vector the first or last normal coefficient is the only one with
nonzero trace. In each tangent direction, the active indices on a span
with start i and degree p are i through i+p. The union is contiguous
over a rectangular interval because adjacent spans share a knot with
multiplicity at most p+1. Retain the sorted tensor product and the exact
side restriction. No geometric matching tolerance enters this step.

Use this same table for both operations.

* Prescribed components constrain the coefficients with nonzero restriction.
  First insert the perimeter knot with degree multiplicity. After strong
  joining, retain each selected control's sparse change of basis to vector
  slots. Slots before the support count are prescribed translations.
  Each other slot represents three free displacement components. A local
  coefficient need not be an independent unknown.
* Visit only incident loaded spans and clip quadrature to the stored
  rectangle. Integrate each rational basis against area and oriented
  area once per distinct loaded region. Pressure uses the negative
  oriented weight. A total force uses the scalar weight divided by the
  integrated area of its entire selection. Apply the transpose of the
  same change of basis, including prescribed slots for reactions.
  Gravity stays a volume integral.

The table contains active regions only. It lives with the field, uses
zero-based indices and is rebuilt on every solve. A missing region, empty
trace, budget overflow, unresolved knot, incomplete integration or absence
of a required slot prevents a usable result. Existing regularity and
analysis gates apply unchanged. No STEP inference, spatially varying displacement
interpolation, point force or new geometry admission.

From tools/column-elasticity run
`cargo test --locked --lib -- tests_load_sets:: tests_parent:: tests_boundary:: --skip generated`.
The seeded index check compares 50 rectangles on repeated knots against
an exhaustive basis-support scan. The public block tests check cubic
basis integrals on coarse and refined traces, transformed copies, two
different pressures on a shared span, resultant and moment. Existing
partial support and orientation checks apply as well.

## Grading at shoulders and supported sheets

In `solve_graded`, the additional option marks the edge between a free
wall and a partial contact on the same continuing side when a free
transverse side also terminates on the opposite chart. Map the station
through the signed interface permutation. Insert the contact break and
grade both transverse parameters of each incident volume with the same
quarter-step rule as for clamps. Transfer only the selected lines for
the extra hop. This handles partial-contact shoulders.

Break each exterior chart side at its existing spline knots. For each
span, group unordered endpoints and the parametric midpoint in exact physical coordinates. Require two charts
and strictly positive dot products of each inward tangent with the other
outward normal at the midpoint. Mark the two transverse parameters on
both sides. Skip smooth, convex and ambiguous pairs. This mesh heuristic
can miss different edge clocks, subdivided edges and varying dihedrals.
It never certifies sewing, changes the CAD or introduces constraints.
Report identical knot plans after transfer at the same effective pitch.
Check the residual sharp edges on a finished step and a rib under 50
seeded similarities. A convex bevel alone should add no grading.

A common line between two identical supports inside a single Cartesian
plane no longer initiates grading. Both control nets must lie in the same
exact plane. The mapped interval must be fully covered on the opposite
side with the same Cartesian prescription. Otherwise retain grading.
The normal restraint direction, strong trace and immutable geometry are
unchanged. No physical tolerance is used to suppress a mark.

The tests cover 50 seeded poses of a counterbore with a multi-parent
base, a single isolated support and the two transverse directions at
the shoulder. The paired engine checks the two distinct cylindrical
pressures on an 8 mm study. This is an energy regression. Local stress
at an unrounded re-entrant edge is not qualified.

## Equilibrium on highly unequal spans

Parent joins eliminate dependencies exactly. Before imposing the
prescribed values the reduced basis, including the virtual translations
on the supports, reproduces each component of a constant displacement.
Thus for the stiffness block row i and a common vector c,

    sum_j K_ij u_j = sum_j K_ij (u_j - c).

Set c to the vector of the current row slot. This removes rigid offsets
from the residual and reaction calculation. Compute reactions on the
original support variables. Do not distribute any part of a global
imbalance back to the supports. Check the original assembled matrix
against all three translations, separately per scalar row and relative
to its absolute row sum, before taking differences. A missing coupling
must be rejected. This identity is inapplicable to an elastic foundation.
The column formulation keeps the unshifted calculation.

At each physical quadrature point form the column of all gradients
multiplied by the square root of the positive integration weight. Add
the lower triangle of its Gram matrix in bounded tiles. Compensate
the additions between tiles and between repeated stiffness blocks.
Tile boundaries have no geometric meaning. The degree, quadrature,
exact interface transform, material and loads remain unchanged.

Solve once by sparse Cholesky. A failed native equilibrium can trigger
up to three corrections with the same factor on the free residual.
Prescribed values remain fixed. Check the original force vector and
original prescriptions after every correction. The relative reaction
gap and free residual must both satisfy the existing `1e-8` gate
(`EQUILIBRIUM_RELATIVE`). Nonpositive work, nonfinite results, an
indeterminate solve or exhausted corrections still refuse.

In `tools/column-elasticity` run `cargo test --locked --lib`. The
regressions cover full and incomplete products with integer oracles,
a deliberately broken component coupling, and 50 seeded partial joins
with a thin neighbor under exact uniaxial compression. Rotate, translate
and rescale each instance. An additional regression uses a width ratio
of 2²⁶. These tests exercise numerical equilibrium. They do not establish
a minimum physical wall thickness or local stress convergence.

## Exterior displacement

The colour plot samples the host skin. Its largest displayed displacement
can change when the same body is rotated because a different set of
vertices lies near the maximum. For a solved parent field,
`Field::exterior_displacement` uses every original exterior region, even
on an unselected face or across a partial interface. The search excludes
the internal parts of a parent side. Positions and displacements are in
millimetres in this library.

Clip each nonempty tangential knot span to the region window. Polar
evaluation gives the Bernstein controls of the homogeneous displacement
on that rectangle. With positive weights the displacement at any parameter
is a convex combination of the projected controls. The largest of their
norms bounds the norm on the patch in real arithmetic. Each of the four
corners gives an attained value. Subdivide the patch with the largest
remaining estimate along the parameter of greater variation. Evaluate the
best witness again on the original analysis spline. This only uses basis
values. A singular inverse Jacobian at a declared vertex still prevents a
stress probe there.

Return the witness, its native address, the largest remaining upper
estimate and the subdivision count. The relative gap is their difference
in norm divided by the upper estimate, or zero for a zero field.
`complete` means this gap is at most the square root of binary64 machine
epsilon. Keep the remaining estimate across the work and queue limits.
An invalid interval, nonpositive weight, missing exterior or nonfinite
field is an error. This computation uses ordinary floating point.
It does not certify roundoff, convergence, stress or a volume maximum.
It never changes the analysis spaces or their quadrature.

Exercise rational fields with known interior and clipped maxima, signed
directions, translations, rescaling and degrees three through eight
(60 seeded instances). Cross-check extraction on repeated knots against
the rational basis. Check exhausted budgets, a zero field and refusal of
degenerate input. The paired engine checks corresponding witnesses on
a rotated and resized study with a pressure on a bevel.

## Whole-face equations and automatic spacing

On complete, distinct parent faces the solver can eliminate one tangent
direction at a time. In each direction solve the two polynomial trace
equations at the same exact, oriented stations as the general join.
Eliminate the second control line first. Its basis is independent on a
whole domain. The surviving first-line coordinates therefore parametrize
the common univariate space. Exchange a free coordinate when another
first-line coefficient exceeds one in absolute value. Each exchange
strictly increases a minor among a finite set.

Apply the two maps to the first face's free weight coefficients. They
must reproduce the entire first denominator and the second denominator
up to a single positive factor, including interior coefficients. Only
then use their tensor product on weighted displacements. Necessity follows
by restricting either parameter at a time. Sufficiency follows because
every product of the common line functions agrees on both faces. This
works for nonseparable common weights as well. A partial face, a self
interface or a different denominator retains the original bivariate
equations. No change to essential conditions or quadrature follows.

Before materializing the grid, count unordered pairs of controls whose
support intervals overlap in all axes. Strictly interior pairs survive
every boundary and join equation, so their count gives a lower bound
on the stored blocks. An explicit mesh request above that bound's budget
fails before allocating the stiffness or factoring the traces and never
changes spacing. The existing sparse assembly check remains mandatory.

Only `solve_automatic` may change the initial spacing. While the count on
all controls before trace elimination reaches the existing sparse block
budget and some base axis has more than one division, double the spacing
and recompute the knot plan. This second count is an estimate. Elimination
can both remove unknowns and add couplings. Preserve the requested grading,
native knots and degrees. Return the effective spacing with the field.
Check convergence independently.

Exercise 50 generated pairs with independent gauges, mixed degrees through
eight, transposition, rotations, scaling and translation against the
uniaxial solution. Check the support count against 50 enumerated knot
plans, discard a candidate with a hidden weight discrepancy before
emitting any row and refuse an infeasible explicit spacing atomically.

### Matrix budget after trace elimination

Capability. On a parent solve, estimate first from the unmodified
knot grids as described above. Once the exact constraints have produced
their reduced equations, check the storage required by the actual
transformation, before bulk quadrature. This check uses indices, including
the slots retained for prescribed directions and reaction recovery. It
does not inspect the load magnitude or a floating coefficient threshold.

For each control let m be its number of reduced vector terms. A control
meets at most D = ∏ (2pᵢ + 1) controls of its own parent, counting itself.
For each ordered pair with row sizes m and n, use 2mn ≤ m² + n².
Summing gives at most ∑ Dm² ordered blocks. Adding the number of vector
slots and dividing by two bounds storage in one triangle. A bound below
the budget can skip the detailed check. An upper bound alone cannot
cause a refusal.

Otherwise, list the controls using each reduced slot. Two controls of
one parent share a positive span exactly when their open knot supports
overlap in every direction. For each slot, visit these neighbouring
controls and mark each lower-triangle partner once, across all parent
copies, constraints and positive spans. This is the structural count
because assembly retains zero blocks until after compaction. Repeated
knots introduce no spurious adjacency. The count is independent of
length units and of axis orientation. A count reaching the existing
block budget reports both values. An explicit spacing stays unchanged.
For exceptionally large maps or empty supports, bypass this diagnostic
and keep the assembler's mandatory checks. A smaller spacing can change
the grid of several neighbours. The block count need not be monotone.

Check 50 seeded partial interfaces, each with a rotated, translated and
scaled copy. Compare with the union of pairs from direct enumeration
of positive elements, with full or component restraints, mixed degrees
through eight and surface grading. Check both sides of the equality
cutoff on every case. The responsible module is
`tools/column-elasticity/src/solve/parents/capacity.rs`. This calculation
predicts structural assembly size. It does not bound Cholesky fill,
machine availability or approximation error.

## Physical probes and isolated vertices

`Geometry::locate` starts at the centre of every candidate knot span.
A poor Newton step from the centre of a skewed cell can miss an entire
strip of an otherwise regular wall. If the centre searches find no
preimage, the same search restarts in the eight octants of each candidate
span. All iterates remain in the closed span. Neither the starts nor the
control hull constitute evidence of material. The evaluated rational
point must be inside the requested physical envelope. A miss remains
unknown. This is a numerical inverse, with no global convergence claim.

When those searches miss, solve the linearized least-squares problem
on the closed parameter box. In a skewed cell, clamping an unconstrained
step component by component can leave a large tangential mismatch.
Try the free optimum if feasible. Otherwise test each face's feasible
orthogonal projection in physical space. For each of its boundary
segments use the best one-dimensional coordinate, including both ends
by clamping. The minimum on the linearized image is attained on one
of those strata. Accept a trial only after evaluating the actual map
with positive determinant and checking its physical residual. The
original envelope still applies. No bound on a display chord is used
for a probe, a support decision, a load, or a CAD certificate.

Each inverse evaluation uses the active knot window of the existing
basis recursion. For degree p the window has 2p+2 knots and returns the
p+1 active values and derivatives. It agrees with the full recursion at
both limits of each nonempty interval, including repeated knots. The
quadrature order and the actual approximation space are unchanged.

Before inversion, evaluate the exact positions of declared isolated
vertices once per geometry. A matching physical request retains the
singular address, including a round trip through SI within floating point
roundoff and the requested reach. This prevents a final regular iterate
from being interpreted as a stress at the singularity. At such a point
`Field::position_and_displacement` uses only basis values. The stress
probe remains undefined. Use the same rule for paths and surface display.
There is no exclusion band sized by the drawing tolerance.

The regression `tests/parent_inverse.rs` generates 50 poses from a
transverse bore. Query the analytical cylinder and contact torus under
translation, cyclic axis changes and uniform scaling. Re-evaluate returned
witnesses with the rational CAD evaluator and include samples in the
void just beyond the allowed reach. The hydrostatic vertex test checks
the actual displacement at each zero and the stress in nearby material.
These checks exercise evaluation of an existing body. They do not
establish geometry or analysis admission for any additional map class.

A second regression checks chord points just inside the void at a
cylindrical bore and the rounded transition of a blind cavity.
For each of 50 seeded poses per input, use an analytical radius to
compute the distance to the material. Probe once just beyond that
distance and once just below it, and verify the actual accepted
position by rational evaluation. Surface display is allowed to find
a point within its chord envelope. A query in the same void with
insufficient reach must return no reading.

## Simple exterior tangent rails

This analysis profile starts with a geometrically valid, oriented native
body with verified material coverage and interface incidence. It does
not infer either coverage or injectivity from a local determinant. No
angle tolerance is applied to an unproved chart. The existing strict
and isolated-vertex queries still refuse the new zero set.

### Exact certificate on each closed span

A candidate is an orthogonal extrusion of positive thickness. Require
positive weights, degree one along the sweep and equal weights for each
axial pair. Every affine control in the second layer must be a common
translation of the corresponding control in the first layer, perpendicular
to its plane. Both transverse degrees are at least two. The two boundary
jets in the section are nonzero and point into the same ray. Verify the
complete rational line or circle identity for each incident curve. At
least one must be circular. An unsupported curve, a skew extrusion or a
rail touching a neighbouring parent has no admission under this rule.

In inward span coordinates \(u,v\) and axial coordinate \(w\), the exact
homogeneous determinant numerator \(N\) has only zero coefficients at
transverse index \((0,0)\), for every axial index. Every other coefficient
must be strictly positive. Positive binomial factors do not affect the
sign test. Let \(m\) be the smallest positive coefficient after conversion
to ordinary Bernstein coefficients. For transverse numerator degrees
\(p,q\ge1\), positivity and partition of unity give

\[
 N\ \ge\ m[1-(1-u)^p(1-v)^q]\ \ge\ m(u+v)/2.
\]

An upper bound of the same order follows from bounded first derivatives
and the exact zero. The denominator \(W^4\) is bounded above and separated
from zero by positive controls. Thus the closed span contains exactly
one simple zero rail. The two fixed coordinates must be parent ends.
Several extracted spans can represent successive intervals of that rail.
If a zero extends across a face, even a successful interior quadrature
cannot supply this certificate.

### Native basis and integration

The analysis uses at least cubic rational functions, with a denominator
bounded away from zero and bounded piecewise parametric derivatives. On
a fixed span the cofactors of the physical derivative are bounded. Each
term of the pulled-back linear elasticity form is therefore bounded in
absolute value by a chart-dependent constant times \(1/(u+v)\). The
integral of that majorant on the unit square is \(2\log 2\). Finite
linear combinations obtained by trace elimination preserve this property.
No uniform conditioning, convergence rate or bounded stress follows.

Use the actual refined knot intervals. Split the transverse square into
two triangles, mapping them by \((r,rs)\) and \((rs,r)\), leaving the
axial interval unchanged. The factor \(r\) in the measure cancels the
first-order denominator in the stiffness integrand. After factoring out
\(r\) analytically, the remaining denominator has a positive lower bound
up to the closed radial edge. Gauss nodes are interior. On a
parent containing a rail, the rule uses twice the requested order
within the supported range, with a minimum of 16. The ordinary floor
for degree and the minimum order 10 on immediate neighbours still
apply. A trial at order 12 on a two-contact cutout failed the
near-contact stress check for a quadratic displacement. This higher
floor prevents that failure in the regression suite. It provides no
uniform error guarantee for other aspect ratios or loads.
Body and surface load integrals have no inverse determinant
singularity. Sampled inversion or lack of equilibrium still fails.

Keep a displacement at each rail address. Refuse stress on the entire
declared segment, including both ends. Cartesian probes also check the
exact endpoint images with a floating point conversion allowance, bounded
by the requested reach. No physical neighbourhood is suppressed.

These checks are local to the stated class. [Takacs and Jüttler, Theorem
5.4](https://www.ag.jku.at/pubs/2011tj.pdf) discusses tensor extension.
Their [subsequent paper](https://www.ag.jku.at/pubs/2012tj.pdf) explicitly
distinguishes zero-angle fillets. [Takacs, Example 4.4](https://webapp.tudelft.nl/proceedings/ect2012/pdf/takacs.pdf)
examines the role of the interior poles on a circular fillet. The
coefficient and integration proof above is specific to this profile.

### Reproduction

The generator varies length, radius, thickness, origin, scale and both
physical and parameter axes on 50 inputs. Negative cases include a zero
side, a higher-order zero, an inversion, a noncircular arc and a skew
sweep. An independent circular cutout supplies an exact volume and a
quadratic displacement under pressure and volume force. Check all six
stress components from three directions at finite distances, both
physical and parametric queries on the rail, and order sensitivity on a
transverse load at fixed degrees of freedom.

```sh
cargo test --locked --release --test solidcraft_columns contact_spans
cargo test --locked --release --manifest-path tools/column-elasticity/Cargo.toml --lib parents::
```
