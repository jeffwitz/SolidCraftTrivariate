# A transverse rectangular cutter crossing an existing circular pocket

The regression in `tests/transverse_profile_history.rs` uses the real 10 × 10 × 8 mm native history with its upper circular pocket (centre (5,5), radius 2, floor z=5.5) and opening fillet. The new cutter enters from x=0, spans y=4.5…5.5 and z=5…6, and reaches x=4. At y=5 and z=6 the original sharp cylindrical wall is at x=3. Thus there is both a cut through material and an overlap with the original cavity. A separating stock slab cannot represent this operation: the two removed volumes genuinely intersect.

An exact endpoint of the trim on each vertical cutter side y=4.5 or y=5.5 would have x=5−√15/2. It lies strictly between 3 and 4. A regular rational Bézier curve with rational controls and nonzero endpoint weight has rational endpoint coordinates. Consequently an explicit shared trim corner at this point cannot be stored exactly in the current rational control format. Recognizing that obstruction for this corner does not exclude other intersecting geometries with representable trims.

A targeted extension can start with one straight-sided cutter intersecting a cylindrical wall below the opening treatment. Isolate the circle/line roots exactly, classify wall and floor intersections and their orientation, and build shared, identically parameterized interface traces. Algebraic endpoints require either a certified approximation under the existing APPROX contract or a separate owner decision to extend the number representation. Coverage, closure, depth, treatment preservation, independent volume and recomputation are necessary checks before admitting that class. Existing geometry and history stay intact when certification fails.
# A finite transverse rectangle crossing an existing pocket

The SolidCraft witness is an 8 × 8 × 5.25 mm rectangular prism with a
vertical pocket centered at (4,4), of radius 1 mm, with floor at z=3.75 mm
and a fillet on the opening. The second sketch is a rectangle on x=0. Its
swept volume is [0,4] × [3.5,4.5] × [3.5,4.25] mm. The user can reproduce
the test by extruding the sketch 4 mm into the original solid. This reaches
the straight part of the old cylindrical wall and the old floor.

## Two partition attempts

1. A plane parallel to the two extrusion axes would have constant y. The
   original and new cavity interiors overlap in y, so this plane cannot
   give two separated native section problems.
2. A plane behind the transverse floor would have constant x. The new
   cutter reaches x=4, while the old cylindrical void reaches x=3 at y=4.
   The Cartesian backing construction cannot separate the two cavities.

Building both tools independently and subtracting the entire new tool would
remove the void twice. The swept rectangle has volume 3 mm³. Its overlap
with the old void is exactly

    (4.25 − 3.75) · ∫[-1/2,1/2] sqrt(1 − t²) dt
    = (sqrt(3)/4 + π/6)/2 = 0.478305738745259 mm³.

The original solid measured 331.28227036647536 mm³. The analytical removal
is 2.521694261254741 mm³, giving a predicted 328.7605761052206 mm³. An
independent SolidCraft/SMLib Boolean measured 328.76057610522065 mm³. This
Boolean was used exclusively as an oracle in a separate document.

## Why an exact rational vertex is unavailable

The first contact of each straight side y=4±1/2 with the old wall is at
x=4−sqrt(3)/2. At the top of the cut the three meeting surfaces determine
a vertex with that irrational Cartesian coordinate. A rational NURBS
endpoint with integer homogeneous controls cannot represent it exactly.

For two orthogonal circular cylinders of unequal radii, even the
intersection curve can lie outside piecewise rational parametrizations.
Eliminating coordinates from x²+y²=R² and y²+z²=r² gives
w²=(R²−y²)(r²−y²), with w=xz. For 0<r<R the quartic has four simple roots
and defines a smooth genus-one curve after projective normalization. A
nonconstant rational parametrization of the original intersection would
induce one of that curve.

A next construction can use certified approximations under the existing
APPROX contract, sharing the same intersection traces on both surfaces and
proving the bound, trim junctions, material coverage, orientation and
incidence of the resulting volumes. Algebraic vertices would require an
extension of the persistent coefficient representation. The current native
transaction refuses this crossing before publishing a replacement body.
