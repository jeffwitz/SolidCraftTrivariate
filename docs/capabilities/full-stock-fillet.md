# Complete edge fillet with inherited end faces

**Capability.** `edge_ops::rolling::whole::construct` takes the same
body, station axis, two cyclic end bits, radius and span counts as
[the certified strip](rolling-original-ends.md), plus a fresh operation
identity. A single isolated, certified, constant-weight polynomial
parent of total degree at most two must have one whole owner per side.
Both supporting walls may curve. The original end surfaces clip the
fillet even when a contact on the other wall must run beyond the end.
The result is a native body in the existing format and a physical
distance bound over the entire fitted surface.

## Exact stock restriction

Work in normalized cyclic coordinates (u,a,b), with a and b increasing
inwards from the selected sides. Keep the station u unchanged. Reuse
the eight-chart layout of the [section](rounded-nurbs-section.md).
The two outer collar faces take half of the same fitted arc each.
At a fixed station each wall strip starts on the corresponding rail,
ends at parameter one and stays on the exact support. Interpolate
linearly between the outer and inner layers in **parameter** space.
The four inner rectangles have fixed transverse coordinates.

For each local piece, compose the three polynomial coordinates with the
original Cartesian map by exact Bernstein products. The largest degrees
are (6,6,2) on the collars, (6,2,2) on the walls and (2,2,2) in the core.
For p ≥ 2 and equal spans, the adjacent endpoint planes must agree
and be the arithmetic mean of their two neighboring planes. Removing
both copies of the shared plane and using p−1 internal knots is the
inverse of midpoint knot insertion. Check every coefficient before
joining, in both directions. Store the result only if lossless in the
native coefficient budget.

Each retained boundary face lies on its original surface, including
u = 0 and u = 1. Its owner and source lineage survive subdivision.
The old local parameter domain is obsolete. The added faces carry the
operation and both support lineages. This preserves the source surfaces
and untouched material. The end *outlines* necessarily lose the corner.
Only the [rolling strip](rolling-original-ends.md) has a geometric
approximation, bounded by APPROX on the quantized input.

## Validity and regularity

Check the transverse control coordinates of the arc, monotone from one
wall to the other, strictly inside except for the two clamped contact
jets. The remaining outside contour follows the original square from
one contact to the other. The composed charts share whole, exactly
matched internal sides. For fixed u, the signed transverse Jacobian
has a strictly positive Bernstein net after accounting for the two
chosen side orientations. The slice boundary is simple. Oriented
winding numbers of the eight disks sum to one inside and zero outside
because the interior edges cancel. All regular preimages contribute
with the same sign. The closed-span test and opposing shared sides
extend the tiling to edges and vertices. Distinct slices stay disjoint
by source injectivity. This proves positive orientation, no folds or
material gaps, and regularity including the contact rails. No singular
line is admitted. C1 is internal to each spline. Displacement sharing
across parents remains a solver responsibility.

Refuse failed strip proofs, ambiguous owners, missing or reused identity,
nonmonotone trims, insufficient interior room, inconclusive orientation,
failed knot removal, storage overflow and sewing failure. Preserve the
input on failure. No fallback to a shortened body. Multiple source
spans, general weights, variable radii, interacting fillets and corners
are outside this operation. There is no host or solver default change.

## Replay

Run `cargo test --profile checked --locked --offline --test whole_rolling`.
The solid tests cover 50 seeded warped parents and all transformed copies,
exact analytical tests on the six inherited walls of both references,
identity and immutability, knot joins and native replay.

For either reference, use the same arguments with and without `--step`.

```sh
cargo build --profile checked --locked --offline --example whole_fillets
exe=target/checked/examples/whole_fillets
for name in trihedral_saddles rolling_domes
do
  src=tests/references/$name.json
  "$exe" "$src" column0/patch0_layer0 0 00 2 2 8 round > "$name.json"
  "$exe" --step "$src" column0/patch0_layer0 0 00 2 2 8 round > "$name.step"
  python3 tests/references/rounded_section_integral.py "$name.json"
done
python3 tests/references/whole_fillets.py trihedral_saddles.json 0.000982029
python3 tests/references/whole_fillets.py rolling_domes.json 0.000985863 --domes
```

With a Python environment containing FreeCAD and Part, generate the planar
control and check both solid differences against the independent stocks.

```sh
python3 tests/references/rounded_section.py --stock tests/references/trihedral_saddles.json flat.json
"$exe" --step flat.json column0/patch0_layer0 0 00 2 2 8 round > flat.step
python3 tests/references/whole_fillets_step.py flat.step \
  tests/references/trihedral_saddles.json trihedral_saddles.step \
  tests/references/rolling_domes.json rolling_domes.step
```

The Python probes solve independent offset equations using normalized
Cartesian normals. Their maxima are sampled diagnostics. The explicit
uniform proof is in the kernel. A regular chart and matching pressure
resultant do not establish displacement or local stress accuracy.

## Native pressure replay

Build the existing solver. Inspect the printed regions on each saved
body before replay. For these two immutable outputs the indices below
are the eight descendants of the original lower station face and the
two new rolling faces respectively. They are local indices for this
replay only. Editing a body requires re-resolving its lineage.

```sh
cargo build --locked --offline --release --example parent_field --manifest-path tools/column-elasticity/Cargo.toml
solver=tools/column-elasticity/target/release/examples/parent_field
for name in trihedral_saddles rolling_domes
do
  "$solver" "$name.json"
  "$solver" "$name.json" 0,2,5,7,9,10,12,13 3,6 1 70000 0.33 20 0 8 > "$name.log"
  python3 tests/references/rounded_section_integral.py "$name.json" "$name.log"
done
```

For these replays both native bodies have eight parents and eleven joins.
FreeCAD read one valid solid each and found zero volume outside the
original stock. The separate cut-out volumes were 51.537783 and 43.869415
mm³. Each pressure solve used 7,404 free scalar coefficients on 140
analysis spans. The analytical-normal probes sampled 33,153 points per
body. The respective maxima were 0.06202 and 0.03794 µm rounded upwards,
below uniform bounds of 0.983 and 0.986 µm. The two reference bodies are
synthetic. The pressure check establishes the force and volume balance
on these examples only. It is not a stress or convergence claim.
