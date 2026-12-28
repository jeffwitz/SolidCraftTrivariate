# Rolling on polynomial support walls

**Capability.** Extend the [closed section](rounded-nurbs-section.md)
and [smooth station knots](smooth-rolling-spans.md) to a single
constant-weight, single-span polynomial tensor parent. The station edge
and both support walls can curve in their own parameter directions.
Use the same selection, physical radius, proof count and bounds as for
trilinear sections. All original support coordinates are normalized.
The source is immutable. New end cuts still follow the contact stations.

## Keeping the walls

Let F be the original polynomial of degrees s,a,b in cyclic order from
the station axis. Use the same convex reference prism and dual frame
over all eight volumes. On the core, compose F exactly with the existing
station interpolation. With a trim fit of degree k the three degrees
are bounded by (ks,s+a,b). Continuing only the two boundary layers
linearly would flatten a curved opposite wall.

For the strip leading from a trim to a far wall, let z run from the
collar to the far wall and y from the original support to the core.
Denote by L the linear interpolation in y of the exact bottom and top
restrictions. Let G(y) be the original **far** wall evaluated at its
corresponding contact station and transverse parameter, with the
longitudinal variable suppressed. Use

    L(z,y) + z [ G(y) − (1−y) G(0) − y G(1) ].

The correction vanishes at the collar and both bounding layers. For
z = 1 the far wall is reproduced exactly, because the core reaches
the same station there. The strip adjacent to the first trim has
degree bounds (k(s+a),s+a,b). For the second use (k(s+b),b,a),
allowing exact degree elevation. Match each half-envelope to its core
edge by homogeneous interpolation and elevate transverse columns as
needed. The entire core and both strips are reconstructed with exact
tensor polynomial interpolation at those degree bounds.

For a single fitted polynomial span, remove redundant station degree
only if exact re-elevation reproduces **every homogeneous coefficient**.
For several spans keep common degrees and verify station knot removal.
The nonoverlap and orientation proof uses the final encoded maps.

## Storage, refusals and analysis

Higher polynomial compositions raise the station denominators to
powers. When proposing poles for those sections use a common multiple
of the start and span-step denominators, shifted by powers of two to
at least 25 bits. Source controls, stations and arithmetic on accepted
poles stay exact. Recheck the full continuous rolling and regularity
proofs with the original APPROX limit. The envelope-only and trilinear
proposal rules are unchanged.

Refuse variable input weights for this solid construction, multiple
input spans, inconclusive injectivity, layout failure, proof or storage
overflow and any original section refusal. The broader rational contact
and envelope operators remain available separately. The mechanical
solver's degree, quadrature and field gates are unchanged. Existing end
faces, interacting rounds, variable radius and host editing remain open.

## Checks

The independent curved-wall example in mm is

    x = 40 u
    y = 36 v + 2 u(1−u) + 2 w(1−w)
    z = 32 w + 4 u(1−u) + 2 v(1−v).

For fixed v or w at either end the remaining transverse parameter
can be recovered directly. Check those exact equations on all four
support walls including the corrected far strips. A second check
solves three offset equations and compares the two saved fillet faces
with the analytical rolling arc. The single-span and multi-span
builders are both exercised. The seeded generator uses 50 instances
plus rotated, translated and uniformly scaled copies. Retain the
non-dyadic station cases that originally overflowed native storage.

```sh
cargo test --locked --offline --release --test polynomial_rolling --test rounded_section --test rolling_envelope
cargo build --locked --offline --release --example rolling_contact
op=target/release/examples/rolling_contact
source=tests/references/rolling_domes.json
id=column0/patch0_layer0
$op --section 2 finish "$source" "$id" 0 00 9/20 11/20 2 96 > domes.json
$op --section 2 finish --step "$source" "$id" 0 00 9/20 11/20 2 96 > domes.step
python3 tests/references/rolling_saddles.py domes.json 3.801e-5 --domes
# Use FreeCAD Python with the planar limit built in rounded-nurbs-section.md
python3 tests/references/rounded_section.py flat.step domes.step
cargo build --locked --offline --release --manifest-path tools/column-elasticity/Cargo.toml --example parent_field
solver=tools/column-elasticity/target/release/examples/parent_field
$solver domes.json
for q in 8 12
do
  $solver domes.json 0,2,5,7,9,10,12,13 3,6 1 70000 0.33 20 0 "$q" > "domes-$q.log"
  python3 tests/references/rounded_section_integral.py domes.json "domes-$q.log"
done
```

For these saved face ordinals the start is fixed and only the two
fillet regions carry the 1 MPa pressure. The continuous surface bound
is below 0.00003801 mm. The independent 66,625 probes on the saved
trivariates gave a maximum below 0.000000956 mm. The STEP reimport and
independent volume integral give 4616.226374 mm³. The native solver
uses 1,440 free coefficients and 15 analysis spans. The two quadrature
orders return 0.00022945644 N mm and (0, 8.4290574, 8.3723349) N to
the displayed digits. The longitudinal resultant vanishes by symmetry.
For the 12/18 order oracle comparison the two estimates of that
component differed by 4.13e-17 N. A purely component-relative check
failed at zero, so the oracle includes a rounding floor of one ULP
of the resultant norm. No change to a geometry or solver tolerance.
These checks do not qualify stress or displacement convergence.
