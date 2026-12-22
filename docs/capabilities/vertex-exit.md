# First-hit diagrams for oblique openings in a box

**Capability · Rust geometry.** `section_patches::side_exit::compile_spatial`
takes a `SpatialRequest` and constructs the **remaining material**. Supply the
box, the entry sketch and a direction. The caller does not specify the exit
faces, a target vertex, cuts or a mesh. A ray stops at the **first** plane it
meets. A change of first plane splits the wall, not the design operation.
This is a static constructor, not a general solid Boolean or a U0-E edit.

## Try it with one sketch

The [example](../../examples/vertex_exit.rs) fixes a 60 mm cube and one
closed rational cubic spline. Give a **new directory** and three **world**
components (integers or fractions). It reopens the serialized NURBS body
before exporting its boundary. Only the direction changes here:

```sh
cargo build --release --locked --offline --example vertex_exit
bin=target/release/examples/vertex_exit
"$bin" my-bottom  1 -1 -6
"$bin" my-edge    1 -1 -1
"$bin" my-corner  1 -1 -2
```

| World vector | First faces reached from this sketch | `exit()` |
|---|---|---|
| `1 -1 -6` | Bottom | `Opposite` |
| `5 -1 -4` | Right | `Side` |
| `1 -5 -4` | Front | `Side` |
| `3 -1 -6` | Right and bottom | `AcrossEdge` |
| `1 -3 -6` | Front and bottom | `AcrossEdge` |
| `1 -1 -1` | Right and front, **not** bottom | `AcrossEdge` |
| `1 -1 -2` | Right, front and bottom | `AcrossVertex` |

For `(1,-1,-a)` the ray from `(x,y,60)` travels by `(t,-t,-at)` with
`t = min(60-x, y, 60/a)`. For the ray from `(30,30,60)` the two side
planes tie at `t = 30`. For `a = 1` that point is halfway down the vertical
edge. For `a = 2` it is the removed corner. For `a = 6` the ray
stops at the bottom **before** it reaches either side. The kernel checks
the entire sketch, not just this ray. These examples do not imply that
every direction or simple loop is admitted.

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
  with slope `-dz/dx` and retain the strip layout. Otherwise require both
  lateral components nonzero. No other axial directions, snapped targets,
  host Booleans or alternative engines on refusal.
- Require one certified polar turn about the derived centre, on both the
  source and the actual contour. This can admit a concave outline. Refuse
  unresolved tangencies, multiple intervals on a switching ray, missing
  correspondence or any incomplete coverage or quality proof. A conservative
  control hull can exclude a geometrically possible cut.

## Construction and error on the quantized input

Let `v = (dx,dy)/dz`. Select each downstream side coordinate `bᵢ` by the
sign of `vᵢ`. The opposite corner projects back to `c = b − H v` on the
entry plane, not necessarily inside the opening or even the box. At entry
point `p` the first depth and the lifting map are

```text
T₀(p) = (b₀-p₀)/v₀,    T₁(p) = (b₁-p₁)/v₁,    T₂(p) = H
D(p) = min(T₀(p), T₁(p), T₂(p))
F(p,t) = (p + v t D(p), t D(p)),     0 ≤ t ≤ 1.
```

**Classify the minimum, not all line intersections.** The
[diagram](../../src/section_patches/side_exit/diagram.rs) excludes face `k`
if one `λ` in `[0,1]` satisfies `λ Tᵢ + (1−λ) Tⱼ < Tₖ` for every control.
The feasible interval is the intersection of rational linear inequalities.
Affineness extends the strict inequality to the whole control hull, and
`min(Tᵢ,Tⱼ)` is no larger than that combination. Compare the remaining
pair by the extrema of `Tᵢ−Tⱼ`; a zero extremum is not a transverse chord.
Failure to exclude any face is **not** evidence for a three-face exit.

| Candidate | Centre for the polar proof | Switches on the contour |
|---|---|---|
| One plane | Midpoint of the control bounding box | None |
| Two planes | Project that midpoint orthogonally onto their equal-time line | Two ends of one chord, one on each ray |
| Three planes | `c`, now required inside the opening | One on each active ray `v`, `(-v₀,0)`, `(0,-v₁)` |

In the three-plane case, the opposite rays are **not** seams: a third
plane wins first. In every case require the centre strictly inside the entry
rectangle and the chosen polar proof. Check the actual first planes again
on the complete lifted sectors and require exactly the candidate set.

1. Strict polar ordering of each chart's controls and one turn give one
   hit per switching ray. Try the source charts and, if necessary, their
   exact halves. Reuse endpoint hits. Require at most one interior switch
   per piece. Isolate it by the homogeneous cross product with the ray,
   not on a tessellation.
2. Use the [exact split or bounded correction](edge-exit.md#exact-or-bounded-on-quantized-input)
   with the largest absolute normal component as pivot. Rational roots stay
   exact. The proxy denominator budget is 8192 for a vertex and 2048 for a
   chord (1024 locally on a half chart), reserving bits for homogeneous
   restrictions. This never relaxes the physical tolerance or limits the
   exact rational root test. For an irrational root let `delta` be the
   homogeneous shift, `w` the minimum control weight, `du` the parameter
   uncertainty and `S` a speed bound including the piece’s clock length.
   The entry error is at most `|delta|/w + S du`. At fixed `t` the lift is
   continuous piecewise affine in `p`. The opposite hit is a translation;
   for side `i` the derivative takes `z` to `(z − v zᵢ/vᵢ, −zᵢ/vᵢ)`. Its
   Frobenius norm `sqrt(1+|v|²)/|vᵢ|` bounds the Euclidean stretch. Multiply
   the entry bound by the largest such norm to cover **all** fractions,
   both lips and all edge contacts. Require the maximum `≤ APPROX`
   (1 µm). `deviation()` returns zero for exact geometry. Otherwise store
   the method, domain and rational bound in each wall's existing metadata.
3. Enclose the contour in a convex rim. For a chord or single face,
   [inset the available rectangle](../../src/section_patches/side_exit/spatial/rim.rs)
   about the centre or distribute the control-hull margins. Trim corners,
   insert the chord stations exactly and exclude earlier inactive hits.
   For a vertex, keep the corner on the side/side ray and trim the other
   three corners of a rectangle scaled about `c` by `2/3`, `3/4` or `4/5`.
   Pair the stations of the actual contour and the rim. Require **both**
   boundary nets of each sector to lie in the same first-hit region.
   These regions are convex; `D` is affine on each and agrees across ties.
   Search 2–6 parts per whole chart scaled to the retained intervals,
   4, 8 or 16 axial spans and 1, 2 or 4 radial spans per sector.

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
If a trilinear fill span lacks a proof, try exact midpoint knot insertion
along one or two parent axes. This balances the unit-span coordinates
without moving a point of the solid or changing parent identity or trace
domains. Check **every** resulting closed span against the same limits.
Require `det J > 0` and `κ₂(J) ≤ SHARED_MAX_KAPPA` (50) everywhere, including
both sides of each seam. Refuse an incomplete proof, budget overrun, invalid
traces or unrepresentable native data without modifying the previous body.

**Analysis.** Not qualified. The condition limit applies to the geometric
map, not to an assembled stiffness matrix. No field, quadrature, stress,
editable host feature or persistent selection across reconstruction. The
native body stores the geometry and interfaces; `bounds()` accompanies
the Rust result.

**STEP.** The example uses `export_step()` by default. Some placements of
an oblique side/side chord exceed the integer range of temporary extracted
coefficients even when the native body is representable. `--split-edges`
explicitly requests `export_step_split_edges()` on the same reopened body.
This is a different boundary presentation, not a retry or a second solid.
Both can refuse. Construction and export precede output directory creation.

## Independent checks

[Tests](../../tests/vertex_exit.rs) cover the freeform loop, circle, oval,
all four lateral sign pairs, off-centre directions and an exact conic on a
non-cube. Run 50 seeded sketches with alternating winding in five placements
(original, translation, axis permutation, scale, combined rotation/scale and
translation), once for a vertex and once distributed over the six other
exit sets. Check the exposed plane pairs, wall rulings and source clocks.
Independently integrate volume and centroid from the source by polar triangles
(vertex) or Green's theorem (one or two faces), without the constructor's
splits. Numerical comparisons are diagnostics. The independent closed-span
oracle uses exact arithmetic on the saved tensors, subdividing distorted
trilinear spans for the proof only.

The [replay](../../tests/regressions/first_hit_replay.rs) compares 45 placed
library bodies and 13 example directions to the
[pre-change digests](../../tests/regressions/first_hit_replay.sha256) from
`69cddc01`. It compares the complete native serialization and the
default STEP after reopening, excluding only the STEP header time. This
protects earlier successes, not refusals that are now admitted. Build
`build/sweep-occt` as in [the side exit checks](side-exit.md#regularity-and-checks).

```sh
cargo test --release --locked --offline --test vertex_exit
SCT_SWEEP_OCCT="$PWD/build/sweep-occt" cargo test --release --locked --offline \
  --test vertex_exit -- --ignored --nocapture
python3 tests/references/side_exit_bounds.py build/vertex-exit-cases/*.json
python3 tests/references/side_exit_bounds.py build/first-hit-cases/*.json
```

Open CASCADE and Python are independent offline checks only, not required
for the Rust example, export or library.
