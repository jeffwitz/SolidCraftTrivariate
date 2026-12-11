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
