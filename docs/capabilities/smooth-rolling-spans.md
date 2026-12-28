# Rolling section with smooth station knots

**Capability.** `edge_ops::rolling::section::smooth` takes the
[section selection and radius](rounded-nurbs-section.md), a number of
equal spans in the first contact's normalized station, a proof count
**per span**, and a fresh operation identity. Both counts must be positive
and their product must fit the shared extracted-cell budget. The body,
identity and face-ownership requirements are unchanged. The result is a
new solid with independent end cuts. No new native format or change to
solver tolerances. The [polynomial wall extension](polynomial-rolling-walls.md)
can require higher degrees than the trilinear bounds below.

## Construction and proofs

In one fixed frame interpolate the eleven rolling state and tangent
quantities quadratically on each span, using both ends and the midpoint.
Retain each rounded middle pole. Replace each interior endpoint by the
exact arithmetic mean of the neighboring middle poles. With equal
station widths the two first differences now agree exactly. Keep the two
outer endpoint values rounded as in the one-patch fit. Rounding only
proposes geometry.

Run the [uniform bound](curved-rolling-envelope.md) separately on each
span and pass each final interval enclosure into the next span's first
uniqueness test. This prevents a switch of the exact branch at a knot.
Use the maximum proven contact and envelope deviations over the closed
spans. Both must meet APPROX. A single quadratic proposal can exceed this
budget. For example the entire saddle interval below is refused with one
span, even with 512 proof boxes.

Compose the exact support restrictions and tangent vectors as before.
The state quadratics are C1, so their polynomial compositions are C1
in station. On trilinear stock the composed bilinear supports have
degree at most four. Multiplication by the fitted quadratic conic
weight gives degree at most six. All eight volumes use the same
reference polygon on every span. Strict column dominance survives
the positive longitudinal rescaling of the reference interval. The
global prism proof therefore applies across the station cuts as well.

Restore a common homogeneous gauge using the polynomial inner layer,
check full end rows exactly and concatenate each parent's controls.
Remove one copy of each interior knot, requiring bit-exact homogeneous
reinsertion in rational arithmetic. A degree p station line retains
multiplicity p − 1. This gives C1 at the interior station knots. It does
not enforce derivative continuity across distinct parent interfaces.
Refuse unproved continuation, any original section or surface failure,
row disagreement, unsuccessful removal, degree or storage overflow.
Retain eight design volumes independently of the span count.

## Verification

The generated test checks 50 warped parents and their similarity copies,
including rotated axes and reversed ends. It independently compares
extracted end rows and one-sided homogeneous first differences.
Additional cases check refusal, serialization and STEP. For the saddle,
SciPy evaluates the saved volume faces against independent analytic
offsets. An independent tensor integral checks the volume and expected
resultant. FreeCAD reads the multispan STEP as one valid 26-face solid.

```sh
cargo test --locked --offline --release --test rounded_section --test rolling_envelope --test rolling_contact
cargo build --locked --offline --release --example rolling_contact
op=target/release/examples/rolling_contact
source=tests/references/trihedral_saddles.json
id=column0/patch0_layer0
$op --smooth-section 4 finish "$source" "$id" 0 00 1/5 4/5 2 128 > smooth.json
$op --smooth-section 4 finish --step "$source" "$id" 0 00 1/5 4/5 2 128 > smooth.step
python3 tests/references/rolling_saddles.py smooth.json 2.226e-4
# With FreeCAD Python and the planar limit built in rounded-nurbs-section.md
python3 tests/references/rounded_section.py flat.step smooth.step
cargo build --locked --offline --release --manifest-path tools/column-elasticity/Cargo.toml --example parent_field
solver=tools/column-elasticity/target/release/examples/parent_field
$solver smooth.json
for q in 8 12
do
  $solver smooth.json 0,2,5,7,9,10,12,13 3,6 1 70000 0.33 20 0 "$q" > "pressure-$q.log"
  python3 tests/references/rounded_section_integral.py smooth.json "pressure-$q.log"
done
```

The ordinals above belong only to this saved revision. Clamp all
`finish/section_start` regions and apply 1 MPa inward on both
`finish/rolling_surface` regions, leaving the rest free. The saddle
bound is below 0.0002226 mm. The independent 66,625 point diagnostic
observed at most 0.00000252 mm. The native parent solve used 60 analysis
spans and 3,843 free unknowns. Both quadrature orders returned strain
energy 0.004087994 N mm and resultant (−0.971237, 53.560032, 54.460268) N
to the digits shown. These are replay checks for face selection, load,
equilibrium and integration. No displacement convergence, local stress
accuracy, whole-part edit, FieldCraft UI or general NURBS qualification
is inferred.
