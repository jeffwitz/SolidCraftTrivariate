# Local normal-setback collar — offline J2a

`bevel.collar` takes a clockwise single cycle keyed by design ID, regular
polynomial cubic controls (exact rationals), equal axial and lateral setback D,
APPROX and a budget. Axes: sketch x,y, depth into stock. It builds the **whole
local ring**, not a stock. No caps, blind end, crossings or other boundary
conditions are inferred. See [freeze](../results/recipe-bevel-protocol.md).
No native object, host or tolerance is modified.

For wall C and tangent t, n = rot90(t)/|t| points into material. Form a
quintic proposal w for D n with shared approximate bisector directions at
source joins. Use the same one-sided endpoints when splitting. With
ε=min(APPROX,D/512), prove det(t,w)>0 and
`4 D² det(t,w)² > (|w|² + D² − ε²)² |t|²` by exact Bernstein subdivision.
This proves the distance bound over the full interval including both limits;
their straight bridge lies in the same error ball by convexity. Interpolating
to the original wall reduces the error. This is a declared join policy, not
an exact rolling offset across sharp corners. No new design event or
constant-distance constraint is implied on interior front C+3w.

The meridians sweep C+s w, 0≤s≤3. Prove a single clockwise turn around a
common centre by sector containment and ray winding on C. Strict angular
sign is proved across all s using the three Bernstein rows of the angular
determinant. These loops cannot pass the centre. Positive det(C′+s w′,w)
then implies strictly increasing radius at fixed angle. Hence one-sheeted
coverage. Keep s≥1−depth/D down to depth D, then s≥0 to depth 3D. Two
positive-height rows, each polynomial of degrees (5,2,2), shared homogeneous
traces with unit weights. In J the planar columns are V=C′+s w′ and b w;
third column has planar part g w and height h. Bound squared Frobenius
products using the convex hulls for V,w, lower det(V,w), and inverse shear
−g/(bh). For 2≤b≤3 the bound is convex in b² (constant plus positive
multiples of b² and b⁻²); use both endpoints. Apply subdivision in the
original clock. No physical C¹ or mechanical qualification; only C⁰ here.

Refuse noncubic, discontinuous, reversed, nonregular, incompatible or
uncertified inputs, and budget exhaustion, before returning any result.
GMP rationals via the shared offline module in `src/exact`. The seed and
independent re-evaluation instructions are in [the report](../results/recipe-bevel.md).
