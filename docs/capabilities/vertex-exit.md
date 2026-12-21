# One through opening across a box vertex

**Capability · Rust geometry.** `section_patches::side_exit::compile_spatial`
takes a `SpatialRequest` and constructs the **remaining material**. Supply the
box, the entry sketch and a direction, not a target vertex, exit faces, cuts
or a mesh. `Exit::AcrossVertex` means one connected opening on the two
lateral faces and the opposite face. No cell has to terminate at the removed
vertex. This is a static constructor, not a general solid Boolean or a U0-E
edit of an existing body.

## Try it with one sketch

The [example](../../examples/vertex_exit.rs) uses a 60 mm cube and the same
single closed rational spline for each run. Pass a **new directory** and
three **world** components (integers or fractions). It reopens the serialized
native body before exporting its boundary as STEP.

```sh
cargo build --release --locked --offline --example vertex_exit
bin=target/release/examples/vertex_exit
"$bin" my-edge    1   0  -2
"$bin" my-corner  1  -1  -2
"$bin" my-offset  9 -11 -20
```

In the second run, a ray from `(x,y,60)` travels by `(t,-t,-2t)`, where
`t = min(60-x,y,30)`. The ray from `(30,30,60)` reaches `(60,0,0)`.
Left of the centre at the same `y`, the ray hits the front and bottom
together. Directly behind the centre it hits the right and bottom together.
Towards the front right along `(1,-1)` it hits both sides together. The
**opposite halves** of these lines are not seams: another plane wins first.
In the third run the point aiming at the same corner moves to `(33,33,60)`.
Conversely `1 -1 -6` projects the vertex outside the opening and is
refused: a spatial vector alone does not imply a three-face exit.

## Input and refusal boundary

- Use the [box, frame and rail contract](side-exit.md#inputs-and-limits),
  distinct owners and positive dimensions `(W,L,H)`. Require the positive
  weight controls of the clocked charts strictly inside the entry rectangle.
  Use one ordered, exactly closed clamped NURBS cycle, either winding,
  one or several entities. Retain source identities and protected events.
  Limit both input entities and clocked charts to `MAX_EXTRACTED_CELLS/8`
  and the final span count to `MAX_EXTRACTED_CELLS`.
- Unlike the example CLI, the library vector `(dx,dy,dz)` is rational in the
  **entry frame**, depth positive inward, `dz > 0`. Its magnitude is irrelevant.
  For `dy = 0, dx < 0`, dispatch directly to the [planar rule](edge-exit.md)
  with slope `-dz/dx` (side, edge or opposite). Otherwise require both
  lateral components nonzero and the three-face case below. No retry with
  another direction, snapped target, host Boolean or other engine.
- Write `v = (dx,dy)/dz`. Let `b` select the downstream box corner on the
  entry rectangle by the signs of `v`. Require `c = b - H v` strictly inside
  the entry and a certified single polar turn of the sketch **about c**.
  A concave outline can qualify. This excludes grazing the contour, missed
  vertices, and multiple intervals on a switching ray. A feasible shape
  can still fail a sufficient hull, correspondence or conditioning test.

## Construction and error on the quantized input

At an entry point `p`, the first depth and the lifting map are

```text
D(p) = min( (b₀-p₀)/v₀, (b₁-p₁)/v₁, H )
F(p,t) = (p + v t D(p), t D(p)),     0 ≤ t ≤ 1.
```

1. The three ties for the minimum pull back to rays from `c` in directions
   `v`, `(-v₀,0)` and `(0,-v₁)`. Strict polar ordering of each chart's
   controls and one turn give one hit per ray. Try the source charts and,
   if necessary, their exact halves. Reuse endpoint hits. Require at most
   one interior switch per piece. Isolate it on the homogeneous curve by
   the cross product with the ray, not on a tessellation.
2. Use the [exact split or bounded correction](edge-exit.md#exact-or-bounded-on-quantized-input)
   with the largest absolute normal component as pivot. Rational roots stay
   exact. For an irrational root let `delta` be the homogeneous coordinate
   shift, `w` the minimum control weight, `du` the parameter uncertainty,
   and `S` a speed bound on this piece (including its clock interval length).
   The entry error is at most `|delta|/w + S du`. At fixed `t` the lift is
   continuous piecewise affine in `p`. The opposite hit is a translation;
   for side `i` the derivative takes `z` to `(z − v zᵢ/vᵢ, −zᵢ/vᵢ)`. Its
   Frobenius norm `sqrt(1+|v|²)/|vᵢ|` bounds the Euclidean stretch. Multiply
   the entry bound by the largest such norm to cover **all** fractions,
   both lips and the three edge contacts. Require the maximum `≤ APPROX`
   (1 µm). `deviation()` returns zero for exact geometry. Otherwise store
   the method, domain and rational bound in each wall's existing metadata.
3. Inset the entry rectangle about `c`, clipping the three non-target
   corners. Match the corrected polar cycle to this polygon, pairing the
   switching stations with the same rays. For each ruled sector check **both**
   boundary control hulls in one first-hit region. These regions are convex;
   `D` is affine on each and agrees across ties. Search insets `2/3, 3/4, 4/5`,
   2–6 parts per whole chart scaled to the retained intervals, 4, 8 or 16
   axial spans, and 1, 2 or 4 radial spans per sector. Radial and axial
   refinement insert knots, not new design operations.

## Three separate checks

**Material and topology.** Winding one and positive planar Jacobians give a
single cover between the corrected opening and the inset polygon. The lift
is injective: recover `p = (X,Y) - v Z`, then `t = Z/D(p)` with `D > 0`.
Outside the polygon, intersect the **whole box** with each projected angular
wedge and the exterior half-space of its polygon edge using the same invariant
`p`. This also fills material whose backward ray misses the entry rectangle.
Require simple convex pieces. For each vertex, its incident edge midpoints,
face means and the vertex mean of the piece give a trilinear hex. Adjacent
hexes share the same bilinear faces. Their oriented internal faces cancel;
the exterior quads tile the convex boundary. Together with positive local
orientation this gives unit covering degree inside and zero outside. Match
partial ring/fill interfaces by exact parameter intervals. Check native face
accounting, trace orientation and one proof per span after rigid placement.

**Map regularity.** On each closed unit span of the ring let `M` be the
planar derivative and `n` the axial span count. Subtracting `v` times the
last row from the first two gives `det J = det M · D/n`. Bound `M` by
positive-weight Bernstein hulls. For a planar column `z`, its squared lifted
length is convex in `t`; use `|z|²` at entry and, for side `i`,
`(zᵢ² + cross(z,v)²)/vᵢ²` at exit. The first inverse rows are
`M⁻¹ [I | -v]`; the last row is the derivative of `n Z/D(p)`. Bound the
product of the two Frobenius norms. Use the shared tensor proof for the fill.
Require `det J > 0` and `κ₂(J) ≤ SHARED_MAX_KAPPA` (50) everywhere, including
both sides of each seam. Refuse an incomplete proof, budget overrun, invalid
traces or unrepresentable native data without modifying the previous body.

**Analysis.** Not qualified. The condition limit applies to the geometric
map, not to an assembled stiffness matrix. No field, quadrature, stress,
editable host feature or persistent selection across reconstruction. The
native body stores the geometry and interfaces; `bounds()` accompanies
the Rust result.

## Independent checks

[Tests](../../tests/vertex_exit.rs) cover the freeform loop, circle, oval,
50 seeded sketches with alternating winding, translations, rotations and
uniform scaling, all four sign pairs, off-centre directions and an exact
conic on a non-cube. Compare the reopened wall coefficients to the requested
rulings, all three plane pairs and the source clocks. Independently integrate
volume and centroid from the original sketch by polar triangles, without the
constructor's splits. Numerical comparisons are diagnostics. The exact
closed-span oracle reads only the stored tensors. Build `build/sweep-occt`
as in [the side exit checks](side-exit.md#regularity-and-checks).

```sh
cargo test --release --locked --offline --test vertex_exit
SCT_SWEEP_OCCT="$PWD/build/sweep-occt" cargo test --release --locked --offline \
  --test vertex_exit -- --ignored --nocapture
python3 tests/references/side_exit_bounds.py build/vertex-exit-cases/*.json
```

Open CASCADE and Python are independent offline checks only, not required
for the Rust example, export or library.
