# Three incident chamfers on an orthogonal solid

**Capability, explicit native operation.** `edge_ops::trihedral::chamfer`
takes an audited wide body, a parent identity, three parameter end bits
selecting a stock vertex, three positive rational setbacks in millimetres
along the inward parent axes and a fresh operation identity. The treatment
runs the full length of all three incident edges. Its corner is a plane,
not the intersection of three indefinitely extended bands.

## Admission

The current solid must fill an orthogonal box. Check every span of
every parent for an affine, constant-weight, degree-one map, oriented
positively and aligned to the selected frame up to signed permutation.
The frame must have rational unit vectors. In its coordinates check
containment, pairwise interior disjointness and equality of summed tile
volume to the bounding volume. Require one unambiguous owner per stock
plane, independent of automatic subdivision. Keep feature and lineage,
drop stale parameter intervals on regenerated faces and record the
incident source lineages on the new faces.

Reject missing identities, interior vertices, embedded treatments,
split plane ownership, nonpositive setbacks, setbacks reaching the
opposite face, unsupported maps, storage overflow and any inconclusive
certificate. No edit to the source even on success. No approximation
tolerance, corner recognition by feature name or CAD family dispatch.

## Material and regularity

In local coordinates divided by the respective setbacks write the box
as `0 <= x_i <= L_i`. Keep all three inequalities `x_i + x_j >= 1`
and `x_0 + x_1 + x_2 >= 2`. Split each axis at 1.

* Three low coordinates leave the tetrahedron with vertices (1,1,1)
  and its three neighbors obtained by setting one coordinate to zero.
  Use four vertex charts with controls at barycenters of incident faces.
* One high coordinate leaves a triangle times an interval. Extrude its
  three vertex charts in each of the three possible directions.
* Two high coordinates leave a box. Bisect its low interval at the
  inherited edge midpoint. Three high coordinates leave one box.

The barycentric vertex cells are the regions where the corresponding
barycentric coordinate is maximal. The face restrictions use the same
subsimplex barycenters, so the four, nine, six and one charts meet
without any partial contact. Each chart has a planar quadrilateral
boundary on each side. Its trilinear image stays inside the convex cell
by the control hull property. An oriented injective boundary and strict
positivity of all determinant Bernstein coefficients on the closed
cube give degree one in the interior. Pair full faces by exact corners
and oriented bilinear controls. Require every singleton to lie on a
stock, band or tip plane and rerun the native body and orientation
checks. There is no singular set in accepted maps. Analysis eligibility
is a separate solver decision for the chosen problem and basis.

## Reproduction

Run `cargo test --locked --offline --test trihedral_chamfer`. The
independent signed boundary integral checks removed material for 50
seeded stocks and their rotated, translated and scaled copies. Other
tests cover a parent seam, a conflicting design split, invalid setbacks,
reopening and STEP export. For a separate B-rep check, use a Python
environment providing FreeCAD and Part.

```sh
cargo run --locked --offline --example trihedral_chamfer -- \
  tests/references/trihedral_stock.json column0/patch0_layer0 000 3 4 5 corner --step > corner.step
python3 tests/references/trihedral_chamfer.py corner.step
```

Omit `--step` to obtain the native JSON body instead. The reference
constructs three prism cuts and an independent tip cut. Compare both
Boolean differences and validity of the single STEP solid. The numerical
tolerance in the oracle is for the independent kernel only.

The operation rebuilds the whole admitted stock. It does not claim
arbitrary local continuation on trimmed faces, rolling blends, feature
history editing, or a new desktop command.

For a native pressure smoke test on that one immutable example use the
following commands. The ordinals describe this output only. Inspect the
list again after any design or ordering change. Applications select
regions by lineage.

```sh
cargo run --locked --offline --example trihedral_chamfer -- \
  tests/references/trihedral_stock.json column0/patch0_layer0 000 3 4 5 cut > corner.json
cargo run --locked --offline --release --manifest-path tools/column-elasticity/Cargo.toml \
  --example parent_field -- corner.json 23 4,5,10,13,14,20,22,24 1 70000 0.33 20 0 8
```

The start cap is fixed. A 1 MPa pressure on the retained end cap must
produce a downward load of 1,666 N from its area, balanced by the support.
This only checks load transfer and global equilibrium.

## Mapped junction on curved supports

The separate `edge_ops::trihedral::mapped_junction` entry point takes
three fractions strictly between zero and one. Measure each from the
selected vertex into the **parameter domain** of one untrimmed native
parent. Reparameterizing that parent can change the result. Physical
setbacks in millimetres still go through `chamfer` and retain their
original admission rules. Neither operation makes a rolling fillet.

Require six unambiguous exterior owners, positive weights, no internal
interface or embedded edge and a new operation identity. Use the three
chords from the lower parameter corner as a positively oriented frame.
In its dual frame certify that each derivative column has diagonal entry
strictly greater than the sum of absolute off-diagonal entries. Test all
Bernstein control vectors of the numerator on every span. Dividing by
the positive squared weight and scaling a column by the inverse span
length preserve this convex cone. Hence the Jacobian has positive
determinant by continuous deformation to its diagonal. The integrated
derivative along any parameter segment satisfies the same inequalities.
At a knot plane use either tangential restriction. This proves global
injectivity and positive one-sided determinants, including span ends.

Apply the same disjoint partition to the parameter brick. Compose its
trilinear maps with the homogeneous parent exactly. In each output axis
the degree bound is the sum of degrees of the source coordinates that
vary in that axis. A crossed interior knot must pull back to a coordinate
plane. Split there and recover the controls by exact tensor interpolation
at a unisolvent grid of that degree in each span, in one homogeneous
gauge. Chain rule and injectivity give regular charts and preserve
the material partition. Audit every oriented join again on the resulting
body. Refuse inconclusive proofs, nonseparable knot crossings and native
degree, weight or storage failures. No fitting tolerance is involved.
The operator leaves the source unchanged even on refusal.

Run the seeded rational nets, all vertex choices, 50 transformed copies,
exact composition, knot and near-miss checks with the following commands.
The independent oracle integrates the determinant of three coupled
bilinear saddle terms over the retained parameter region and checks
the exported STEP in a FreeCAD Python environment.

```sh
cargo test --locked --offline --release --test trihedral_mapped --test trihedral_chamfer
cargo run --locked --offline --example trihedral_chamfer -- --mapped \
  tests/references/trihedral_saddles.json column0/patch0_layer0 000 1/5 1/6 1/4 junction --step > saddles.step
python3 tests/references/trihedral_saddles.py saddles.step
```

For a native load check on this immutable output, fix the retained lower
cap and apply 1 MPa inward on the upper cap. The oracle independently
integrates the oriented area vector, including the missing triangle.
The solve checks load transfer and equilibrium only. Local stress and
analysis admissibility on other parents require separate verification.

```sh
cargo run --locked --offline --example trihedral_chamfer -- --mapped \
  tests/references/trihedral_saddles.json column0/patch0_layer0 000 1/5 1/6 1/4 junction > saddles.json
cargo run --release --locked --offline --manifest-path tools/column-elasticity/Cargo.toml \
  --example parent_field -- saddles.json 23 4,5,10,13,14,20,22,24 1 70000 0.33 30 0 8 > pressure.log
python3 tests/references/trihedral_saddles.py saddles.step pressure.log
```
