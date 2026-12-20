# Mitered top perimeter — offline analysis mesh

`analysis_round::plan` takes an isolated rectangular stock in a right-handed
orthonormal sketch frame (bottom centre, +z extrusion), lengths A,B,H, one
whole outside top fillet R, ordered side lineage (+y,+x,−y,−x), and the
caller's quality and size budget. It is not a partial-edge or rolling-ball
corner operator. No other cuts or protected internal faces may be supplied.
Require 0<R<H, 2R<min(A,B), distinct wall IDs, nonempty operation IDs,
positive weights, strict closed-cell Jacobian and proved κ₂ within budget;
otherwise no mesh. Exact on quantized data, no distance tolerance. This
regular profile does not qualify a mechanical basis. No default changes.

At height z above the cylinder centres, the material section is the core
rectangle expanded on each side by r=√(R²−z²); below the centres use R.
Take d=max(|x|−a/2,|y|−b/2) for core widths a,b. d≤0 selects the core.
For d≥0 its maximizing side gives a strip and d gives the radial coordinate;
ties are exactly shared miters. Along that side, the tangent coordinate
ranges from −(l/2+d) to l/2+d for corresponding core width l. This is a
unique affine inverse away from seams. Each meridian has two lower strips
and a quarter disk. Connect both half-radius points to (2R/5,2R/5), then
to the arc split point (3R/5,4R/5). The resulting three quads have the
simple quarter-disk boundary, opposite internal traces and positive planar
Jacobians: degree one inside and zero outside. No polar collapse. The
positive weight gauge in the middle quad cancels physically. The exact
cross-section and strip inverses imply cover without overlaps.

At each meridian point the side shear has magnitude ≤1. In orthogonal
coordinates J has diagonal blocks M and L, and bottom left row sM[0,:].
The inverse row is (−s,0,1)/L. `exact::sweep` bounds both Frobenius norms
with the true L range, including the end miters, and divides no proof leaf
by its parameter scale. Adjacent strip intervals are analytic restrictions;
other joins use C⁰ only pending a higher-order audit. The rim strips
2*nz and 2*nz+1 carry the round on radial high; lower odd strips carry the
stock wall there. Bottom faces are on the two lowest strips and core; top
on the core only (the arc meets its perimeter). `Location` references the
ordered input IDs. See [freeze](../results/recipe-round-protocol.md).
