# Closed profile removal on a native lateral face

The native extrusion command accepts a single closed contour made of the
section planner's positive-weight NURBS spans. Coordinates and depth use
millimetres in the attached sketch frame. The support is identified by its
original extrusion face lineage. A finite cut introduces a pocket floor.
A through cut on the admitted section introduces its wall and an opening on
the opposite face.

## Admitted geometry

* Rectangular extrusion stock, with sides parallel to the sketch frame axes.
  A sketch on any of its four sides may contain a general closed profile
  accepted by the existing exact section planner. The scope includes rotated
  and translated rectangular sections when the face frame follows the stock.
* The same stock with an earlier orthogonal circular blind pocket and native
  treatments on that pocket, provided there is a separating plane and the two
  native constructions certify. In the first construction the separator is
  parallel to both extrusion axes. The complete control hull of the new
  profile must be on one side and every prior pocket, floor and treatment
  surface on the other. The new pocket may be blind or through.
* A finite four-sided rectangular cut also admits a separating plane parallel
  to its entrance behind the new floor. Its backing face is tiled with exact
  rectangles. This allows its lateral projection to overlap the old circle.

The two slabs partition the rectangular stock exactly. The new profile slab
comes from the existing section builder, or the Cartesian box interpreter for
the rectangular backing case. The latter builds occupancy on ordered plane
indices. Each index is mapped to its exact physical coordinate. Native
incidence checks certify the reconstructed subface maps, their orientations
and full parameter coverage. The original pocket requests and subsequent
treatments are replayed in their original world frame, including their own
geometric validity and regularity certificates.

This operation repartitions the stock. Identifiers of design faces on the
original stock are inherited. A curve-source interval is transported only
when its parameter correspondence is certified. Internal interfaces remain
NURBS subfaces. The operator adds no geometric tolerance of its own.
Numerical analysis admissibility is a separate qualification.

Unsupported operand histories, non-rectangular stock, conflicting face
identity, insufficient clearance and unmatched interface charts refuse
the transaction. A missing separator is inconclusive about physical
intersection. In particular a finite non-rectangular cut facing the old
pocket can be disjoint even though its current backing chart cannot be
sewn to a rectangular subface of the old stock.

Run the kernel cases with
`cargo test --profile iter --locked --offline --test transverse_profile_cut`.

## Perforations created in the original extrusion

An untreated, axis-aligned rectangular section may already include closed
subtractive NURBS loops. These are part of the section recipe. They have
no preceding blind-pocket edit. For a finite lateral cut, project the
positive-weight control hulls onto the inward face normal. Require a plane
strictly between the requested floor and every projected removal.
If the original hull overlaps the floor, temporarily bisect the ambiguous
Bézier spans with exact de Casteljau subdivision (at most 12 levels).
Positive weights bound the signed distance from below on every child.
The minimum certified child bound replaces the coarse control bound.
Contact, a point beyond the plane, or an exhausted proof budget refuses
this construction. No subdivision is written to the source sketch. This is
a sufficient clearance test. A refusal does not establish intersection.

The rear section is replayed with its entry wall moved to that plane and
all original loops unchanged. The front band accepts an aligned rectangle
or a closed polynomial profile of three Bézier spans when the following
chart certifies. Use the lowest sketch vertex, order the contour
counterclockwise and split the outgoing span at half and the opposite
span at quarters (one quarter and three quarters). The six resulting
arcs bound two Coons floor patches. Straight spokes connect the contour
to the outer grid. Loft to the Cartesian grid at the separator and
extrude the surrounding patches to the entry face. All joins require
exact oriented trace agreement and complete coverage, including partial
interfaces. The rectangular scaffold is never published as the spline.

The input quantization contract is unchanged. Every warped cell must
pass exact map classification. The grid is a candidate and can fail,
including after re-quantization changes an almost tangent corner.
The operation repartitions the stock and may change parent identifiers.
No arbitrary spline intersection, edge-treatment replay, or general
mechanical accuracy claim is included.

Run `cargo test --release --test perforated_section -- --include-ignored`
for history replay, rollback, a rectangular tool and 50 seeded changes
of depth, position, axis and scale on the quantized spline regression.

## Exterior cap after a lateral profile cut

A first exterior perimeter fillet or chamfer following a separated
lateral profile on an untreated rectangular through-perforated section
can use a clear band at either end. The attached sketch's vertical axis
must point along positive stock Z. This path is independent of the
circular blind-pocket crossing constructor.

The profile control hull must leave strictly more material than the
vertical setback. Choose a horizontal seam beyond that setback and
strictly before the hull. Rebuild the lateral profile below or above
the seam, without moving the sketch. In the clear band the front is a
straight extrusion. Insert its interface breakpoints before fitting
the perimeter so the two sides interpolate the same edge displacement.
The original through contours continue across the seam on matching
restricted maps. Front faces reconnect by exact affine subface overlap.
Check coverage, orientation and trace equality before publishing.

The cap operator retains its usual regularity and approximation rules.
The partition and parent identities can change. Interior rim treatments,
multiple lateral edits and general spline intersections are outside
this extension. An unsupported or unproved edit leaves the previous
revision intact. The generated test in `perforated_section` exercises
50 translated, rotated, rescaled and resized fillet and chamfer cases.
