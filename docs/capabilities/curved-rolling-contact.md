# Oriented rolling contact on curved faces

**Capability · geometric predicate.** Given a stored native body, return
rigorous enclosures of a connected family of constant-radius balls
tangent to two selected incident faces. This is the contact stage of a
fillet. There is no change to the body, topology, STEP or host history.

## Selection and domain

Use `edge_ops::rolling::certify_path` on a single, complete tensor parent
with one positive-weight rational Bézier span in each direction and the
[global chart proof](trihedral-chamfer.md#mapped-junction-on-curved-supports).
The parent may have nonplanar, nonruled rational faces. Select a station
axis k and two end bits for the cyclic successor axes a and b. A has b
fixed, B has a fixed. Face coordinates below are normalized to [0,1].

Specify a positive constant physical radius in mm, a closed interval
strictly inside (0,1) of positive length for the first contact's k
coordinate, and a number of equal proof intervals within the extraction
budget. The second contact has an independent station. No common normal
section, common knot, extrusion, or agreement of the two stations is
assumed. The interval count controls proof work only. `certify` checks
a single interval. The output contains both parameter boxes, both
Cartesian contact boxes, the center box and a contraction bound per
interval. The stored radius stays exact. Display decimals are diagnostic.

## Proof on each interval

Translate to the lower corner and measure lengths in radius units.
Build a positive orthogonal frame from two chords and their cross
product. Rescale axes by rational upper bounds on their lengths, retaining
their exact squared norms in the metric. Transformations of world axes
therefore leave the parameter problem unchanged. On restricted patches
use homogeneous Bernstein hulls, derivative nets and the quotient rule
through order two. All weights have strictly positive lower bounds.

For u in U the six unknowns are v, s, t and three coordinates of C.
For each of S = A(u,v) and S = B(s,t) let d = C − S. Set both tangential
components of d to zero and require d·d = 1. These six equations F
express simultaneous contact with both physical offsets. The tangent
rows use −d·S_i. Their parameter derivatives form the Hessian
H_ij = S_i·S_j − d·S_ij of half the squared distance. The last row
per face is (d·d − 1)/2.

Use a rounded predictor x and fixed rational preconditioner M for the
whole interval. With a closed parameter and center box X of half-widths w,
bound the absolute entries of I − M F_x(U,X) by B. Require every
component of Bw to be strictly smaller than w and the enclosure
x − M F(U,x) + [−Bw,Bw] to be strictly inside X. Banach contraction in
the weighted maximum norm gives one solution in X for every station.
The norm bound also proves that M and F_x are invertible. The implicit
function theorem gives a regular branch. The first contact has nonzero
speed because its first parameter is u. If C' vanished, differentiating
the first two tangency equations would give H (1,v') = 0, excluded
below. When joining intervals, enclose the previous endpoint again
with its station fixed and require containment in the next uniqueness
box. Two merely overlapping boxes cannot certify continuation.

Check the signed triple products for the inward side of both faces.
Require H positive definite over **each entire support** for all enclosed
centers, subdividing the parameter rectangles when necessary. Strict
convexity of the squared distance makes the interior stationary point
the unique global minimum on each face. Lower bounds from Cartesian
control hulls must put all four remaining walls strictly outside the
ball. The open ball therefore misses the entire boundary and contains
interior points next to an inward contact. Connectedness puts it inside
the solid. This proves clearance for the selected balls. Other solution
branches outside the isolation boxes are not classified.

## Refusals and limits

Reject an invalid source, a multi-span parent, invalid selection, radius
or interval, boundary contacts, an inconclusive contraction, a gap in
continuation, incorrect orientation or uncertain global clearance.
Return no partial path. An inconclusive enclosure is not evidence that
the design is impossible. The dyadic predictor and outward interval
rounding control arithmetic cost only. Acceptance has no geometric
tolerance and no sample-only escape.

A complete fillet still needs a bounded representation of the trim
curves and envelope, endpoint treatment, nonoverlap of the swept
boundary, continuation into trivariate parents and the resulting body
audit. There is no IGA admission from this predicate. A varying radius
needs a separate envelope law and station convention.

## Replay

The tests use 50 seeded weighted parents with transformed copies,
a closed-form contact after projective reparameterization, all twelve
saddle edges, a quadratic edge after a rational rotation, connected
intervals and near misses including interference with a third wall.
The example uses a 2 mm ball, with both transverse axes at their lower end.

```sh
cargo test --locked --offline --release --test rolling_contact
cargo run --locked --offline --release --example rolling_contact -- \
  tests/references/trihedral_saddles.json column0/patch0_layer0 0 00 49/100 51/100 2 16
```

For the longer continuity check on the same input, run the following
command. The first contact covers 20% through 80% of the normalized
station coordinate, a projected x extent of 25.2 mm. These 512 intervals
are proof subdivisions. They create no new CAD parents or IGA elements.

```sh
cargo run --locked --offline --release --example rolling_contact -- \
  tests/references/trihedral_saddles.json column0/patch0_layer0 0 00 1/5 4/5 2 512
```
