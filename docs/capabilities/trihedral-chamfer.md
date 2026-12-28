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
