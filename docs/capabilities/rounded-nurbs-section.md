# New trivariate section with a rolling fillet

**Capability.** Build a separate solid between two interior contact stations.
The two closing cuts follow the contact curves. They can be warped and do
not represent the ends of the original part. Never substitute this result for
an in-place edge operation. The source remains immutable.

## Scope

The base class below also has a [polynomial extension](polynomial-rolling-walls.md)
for walls with curvature in both parameter directions. Its curved core
and opposite-wall construction supersede the linear loft where needed.

Use `edge_ops::rolling::section::construct` with the
[rolling envelope inputs](curved-rolling-envelope.md) and a fresh operation
identity. Require a single audited, constant-weight trilinear parent with
unambiguous owners of its four lateral walls. Both selected walls can be
nonplanar bilinear surfaces. The general rational envelope API has a wider
domain than this volume continuation.

The returned native 128-bit body has eight parents with full side matches.
The four original wall features keep their lineage. Two halves of the same
round carry one `rolling_surface` identity. Each new end has its own identity,
`section_start` or `section_end`. Bounds on contact and envelope error refer to
the stored input in mm and use the shared APPROX limit. The envelope is
tangent to both exact support restrictions. No bound on a material difference
from the entire original solid is intended.

## Layout and coverage

Let a,b measure inward distance in parameter space from the selected sides.
Estimate each transverse setback at mid-station and round it to a multiple
of one eighth of its lower enclosing power of two. Use these two positive
values f,g only for the internal layout. Require 3f and 3g strictly below 1.
The convex reference prism is the unit cube in station,a,b with the
additional inequalities

    a/f + 3b/g >= 1
    3a/f + b/g >= 1

The corner path has vertices (f,0), (f/4,g/4), (0,g). The core starts
at (2f,2g) and is divided at 3f and 3g. Two collars join the corner
path to the first f and g of the exposed core edges. Two wall strips
fill the remaining trapezoids. These eight quadrilaterals tile the polygon
by construction. Orient each by its bilinear determinant at all four
vertices. Sew paired full sides by their logical corners, then require
native interface validation and complete boundary classification.

The outer collars use the two exact de Casteljau halves of the patch.
The wall strips continue each trim to the far side of the corresponding
original surface. At station u on A let s be the associated station on B.
The core uses s + (u − s)(a − 2f)/(1 − 2f). Its restrictions are at most
quadratic across the core and of degree at most the fit order along it.
Wall restrictions need at most twice that order longitudinally. Construct
them by exact tensor interpolation, then connect matching layers linearly
in homogeneous coordinates. All inherited outer walls stay on their
supports. The two end surfaces are part of the definition of the new solid.

## Regularity

Use one signed dual frame of the original edge chords for every chart.
Form exact rational derivative numerators and multiply the two transverse
columns by the signed adjugate of the corresponding bilinear reference
map. After this change of coordinates the omitted denominators are positive.
Require strict column diagonal dominance with positive diagonal at **every**
Bernstein coefficient. This proves positive physical chart Jacobians,
including the boundaries, with the corresponding orientation parity.
Across the whole prism each common-coordinate column stays in the same
convex cone. Integrating along the segment between any two reference
points gives an invertible averaged matrix. At a shared side use either
trace along the segment. This proves global injectivity and rules out
interior overlap between distinct charts.

Refuse missing coverage, ambiguous owners, colliding identities, invalid
layout, storage overflow, any failed envelope gate and inconclusive proofs.
Analysis admission remains separate. The parent solver also limits degree,
quadrature and resource use. This operator changes no host or solver default.

## Reproduction

The four Rust tests cover 50 seeded warped parents and their rotated,
translated, rescaled copies, near misses, JSON round-trip and STEP export.
Use a Python environment exposing FreeCAD and Part for the STEP oracle,
and NumPy for the direct integral.

```sh
cargo test --locked --offline --release --test rounded_section
cargo build --locked --offline --release --example rolling_contact
op=target/release/examples/rolling_contact
source=tests/references/trihedral_saddles.json
id=column0/patch0_layer0
$op --section 5 finish "$source" "$id" 0 00 1/5 4/5 2 512 > rounded.json
$op --section 5 finish --step "$source" "$id" 0 00 1/5 4/5 2 512 > rounded.step
python3 tests/references/rounded_section.py --stock "$source" flat.json
$op --section 2 finish --step flat.json "$id" 0 00 2/5 3/5 2 128 > flat.step
python3 tests/references/rounded_section.py flat.step rounded.step
python3 tests/references/rounded_section_integral.py rounded.json
```

OCCT reads the saddle section as one valid solid with 26 faces. Its volume
is 26697.585369 mm³ by both STEP reimport and separate tensor integration.
For the planar limit both directional Boolean differences against an OCCT
fillet report zero at kernel tolerance. The volume differs from the ideal
cylindrical result by about 0.0000092 mm³. Neither numerical observation
replaces the analytical surface bound.
