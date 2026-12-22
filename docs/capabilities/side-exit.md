# Oblique through opening between adjacent faces

**Capability.** Rust geometry only. `section_patches::side_exit::compile(&Request)`
constructs the **remaining material** of a box. The two faces share an edge.
A `Certified` result exposes one `native_nurbs_body_v1` via `body()` and one
`Proof` per extracted unit span via `bounds()`. The body owns all geometry,
oriented interfaces and exposed design regions. The proofs accompany the
result in memory, not a new file format. Use `NurbsBody::from_json` for the
saved volume and `export_step` on that volume. This is a static construction,
not an editable `NativeFeature`, host command or analysis admission.

If the exit face should follow from the direction, use
[`compile_oblique`](edge-exit.md) with the same request. It also admits
a transverse crossing of the lower edge and an opposite-only exit.
For drift along both entry axes, use [`compile_spatial`](vertex-exit.md).

Generate all three sketches and their placements with Rust alone:

```sh
cargo run --release --locked --offline --example side_exit -- side-exit-output
```

Start with `freeform-0.step` and `freeform-0.json` (a single body, not a
recipe). Use a new output directory. The [example](../../examples/side_exit.rs)
uses the [sketch inputs and frames](../../tests/references/side_exit.rs);
construction parameters do not come from exported geometry.

## Inputs and limits

- Distinct stock and removal identities, a right-handed orthonormal
  `PocketFrame` and positive box dimensions `(W,L,H)` in mm. In that frame,
  `x` measures distance **from** the side, `y` runs along the common edge,
  and `z` points into the box. Enter at `z=0`, exit at `x=0`. The generator
  is parallel to `(-1,0,s)` for positive rational slope `s` (depth per unit
  horizontal travel). No component along the common edge.
- One ordered, closed [cycle of clamped NURBS](analysis-rails.md) in the
  entry plane, as one entity or several, either winding, positive weights.
  Preserve entity IDs and protected parameters. Use the existing speed
  proof (ratio 4, up to 32 charts per entity). Require the projected chart
  controls strictly inside `0 < x < min(W,H/s)`, `0 < y < L`.
- The [annulus test](analysis-annulus.md) must prove one simple polar turn
  and a compatible correspondence with a rectangular strip. This permits
  nonconvex outlines but **not** arbitrary simple curves. Try 2 through 8
  equal parts per chart on a fresh construction, with even side stations
  then ray stations. A failed search is not proof of impossibility.
- Exact on quantized input. No fitting, tolerance adjustment, snapping or
  alternate exit. Refuse invalid input, contact with another face, missing
  proof, incompatible joins, unrepresentable native data or budget overrun
  (`MAX_EXTRACTED_CELLS`). The conservative hull test may also refuse a
  physically clear profile. No partial body, change to a previous revision,
  or implicit edit by reconstruction. A later edit must follow U0-E.

## Why the common edge does not collapse

Let `a` be halfway from zero to the smallest chart control abscissa and `b`
halfway from the largest to `min(W,H/s)`. Build the annulus on
`[a,b] × [0,L]` minus the opening. The polar proof, positive sector
Jacobians and winding of its two boundary loops give a single cover of this
planar material. Lift a point `(x,y)` by

```text
(X,Y,Z) = ((1-t)x, y, s t x),    0 ≤ t ≤ 1.
x = X + Z/s,   y = Y,   t = Z/(s x).
```

In particular the exit trace is `(0,y,s x)` of the **original** sketch.
Each wall records the originating entity and its fractional-linear
`sketch_clock`. The lift is injective since `x ≥ a > 0`. Its image is the
strip `a ≤ X + Z/s ≤ b` without the through void. Sweeping all the way to
`x=0` instead would collapse the last generator.

In the `X,Z` section the complement consists of a triangle at the common
edge and a convex pentagon on the far side. In each polygon connect the
vertex mean to the edge midpoints, one convex quad at each vertex. Sweep
these along `Y`. Their boundaries match the two strip sides at the half
station of each generator. The side stations become knots along `Y`, not
separate persistent volumes. The strip also has an internal radial knot.
The three interiors are disjoint by the strip inequality and together
cover the material. The native validator checks exact full/partial traces,
orientation and complete accounting of every face before returning.

## Regularity and checks

**Validity:** constructive cover above. **Maps:** strictly regular on each
closed unit span, including all knots and edges. For the strip let `M` be
the planar span derivative, `det M ≥ d > 0`, `||M||²_F ≤ f`, and
`0 < l ≤ x/2 ≤ h`. On each half-generator the unit-cell Jacobian satisfies

```text
det J ≥ d s l
||J||²_F     ≤ max(1,s²) f + (1+s²) h²
||J⁻¹||²_F   ≤ (1+s⁻²) f/d² + max(1,s⁻²)/l² .
```

These follow by differentiating the lift and its inverse; the last inverse
row is twice the derivative of `t`. `exact::sweep` uses positive-weight
Bernstein hulls, retaining original unit derivatives on proof splits. Use
the straight-sweep proof for the two fills. Require the product bound for
`κ₂²` to be at most `SHARED_MAX_KAPPA²` (50²) everywhere. **Analysis:**
deferred; no assertion about displacement bases, quadrature or stresses.

`tests/side_exit.rs` checks three named designs and 50 seeded designs in
five placements each (including a rational rotation and uniform rescaling).
Check native round trip, all stock planes, source interval coverage and
cross-multiplied wall identities above the polynomial degree bound. Independently
compare volume and centroid by Green's theorem on the sketch and quadrature
on the stored cells; the removed volume is `s ∫ x dA`. Numerical readback
is a check, not the proof. A separate exact oracle uses only the saved
`(1,p,1)` tensors: write `J=A/D` with positive `D`, enclose `A/D` and
`D adj(A)/det(A)` by matrix coefficient hulls and `det(A)/D³` by scalar
ratios. In each linear coordinate `det(A)` and `adj(A)` are at most
quadratic, so recover all Bernstein coefficients from three exact values.

```sh
cargo test --locked --offline --release --test side_exit
cargo test --locked --offline --release --test side_exit generated_invariance -- --ignored
mkdir -p build
c++ -std=c++17 -isystem /usr/include/opencascade tests/references/compiled_sweep_step.cpp \
  -o build/sweep-occt -lTKSTEP -lTKXSBase -lTKTopAlgo -lTKBRep -lTKG3d -lTKMath -lTKernel
SCT_SWEEP_OCCT="$PWD/build/sweep-occt" cargo test --locked --offline --release \
  --test side_exit occt_step -- --ignored --nocapture
python3 tests/references/side_exit_bounds.py build/side-exit-cases/*.json
```

The last two oracles are offline only. The Rust constructor, serialization,
readback and STEP export do not launch Python or Open CASCADE.
