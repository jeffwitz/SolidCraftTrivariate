# Certified external concentric fronts on a planar opening

Kind: Capability. Library primitive `edge_ops::concentric::concentric_fronts`,
not a host tool or new file format. Builds the **outer** distance levels
of the filled region K enclosed by one loop, i.e. into material around a
hole. Reversing the input does **not** make this an inward offset. The
caller supplies ordered rational Bézier spans in an orthonormal section
frame (XY local, z=0, mm), increasing positive distances, and optionally
all the other planar boundary spans. No family, sketch or feature identity
is needed. No edits to the source. Output is returned only as a full family.

## Admission and certificates

- 3..4096 connected spans of degree 1..12 with positive weights. The
  projected control rays about the mean of the span starts must turn
  strictly forward within each span (all ordered pairs have positive
  cross product), and the sequence of endpoint rays must wind once after
  orientation. This is sufficient, **not necessary**. In the determinant of
  the centered homogeneous numerator and its derivative, every ordered
  pair contributes its positive determinant times a positive Bernstein
  factor in the open interval. End tangents are nonzero by the first
  and last pairs. Each span lies within its endpoint angular sector;
  the loop is simple and star shaped. No admission by samples.
- If the control polygon turns monotonically once and all unit normals are
  rational functions, use the existing exact offset constructor and circular
  joins. Convex control chains with positive rational weights follow convex
  arcs by variation diminution (intersection counts with lines cannot
  exceed those of the convex polygon). Tangents match the first and last
  edges. Tangent jumps are filled by the exterior normal cone. Exact output
  storage failures refuse. Exact means on the supplied rational data.
- Otherwise try one **common** convex polygon P with rational unit edge
  normals, independent of all requested radii. This is a geometric envelope,
  not a modified sketch. Approximate fronts require d > `APPROX` = ε.
  Split by exact de Casteljau until each projected control hull lies within
  ε/2 of its chord. Budget 24 levels, 16384 leaves. Take the convex hull
  of the endpoints; require the hull vertices in source order. Check every
  control of every intervening leaf against the **new** chord capsule of
  radius ε/2. A deep dent must not be bridged silently. Keep rational
  normals exactly when possible and propose others by rational half-angle
  projection. Intersect consecutive lines and require each vertex to move
  by at most ε/2, using exact squared distances. Require the normals to turn
  strictly once, with positive correctly directed edges. This proves convexity.
- The continuous nearest projection of each source subchain onto its hull
  chord starts and ends at the chord ends and covers the chord. Interpolating
  the displaced vertices at that same fraction gives a continuous onto
  correspondence moving each source point by ≤ ε, even without monotone
  projection. The straight homotopy is confined to the ε-tube of **each**
  boundary. Outside either tube winding cannot change. Thus the closed
  filled sets have Hausdorff distance ≤ ε, as do their boundaries.
- Emit ∂(P + d disk) as exact lines and rational circular quadratics.
  With successive unit normals n,m and c=n·m, weights are 1,w,w where
  w=(1+c)/2>0; the middle Euclidean direction is (n+m)/(1+c). This
  parameterizes the minor arc with exactly tangent ends. All fronts are
  simple, closed, nested and G1. The distance between successive fronts
  is exactly their radius difference (same convex generator). They need not
  be C2 or have matching parameter speeds. This is **not** a normal-error,
  curvature or original-parameter certificate.
- The filled-set distance functions differ by ≤ ε everywhere. A point at
  distance d from K is outside P and within ε of the computed line or arc
  along its unique projection ray from P. Conversely, along any exterior
  unit normal of P the distances to K at radii d−ε and d+ε bracket d.
  Continuity proves a true level point within ε of the computed point.
  Hence the **two-sided Hausdorff error** to the exterior distance level is
  ≤ `APPROX`, on the complete closed loop. Local folds of the raw normal
  map are not emitted as trajectories. The proof is of the distance set,
  not of a one-to-one pairing with every original spline parameter.
- For each supplied obstacle the shared clearance routine bounds the whole
  source/obstacle pair using positive-weight hulls and subdivision. Require
  separation strictly above twice (maximum radius + error). Thus even a
  competing front with the same travel envelope cannot reach this one.
  A refusal reports an unresolved input pair, **not** a collision proof.
  Empty obstacles mean isolated-loop scope. The caller must establish
  material side, completeness of obstacles and any additional bead clearance.

Refuse invalid inputs, gaps or repeated traversal, unsupported polar order,
uncertified polygon displacement, exhausted budgets, arithmetic/storage or
clearance failures. No guarantee for arbitrary concavities, inward erosion,
medial event classification, variable bead width, true 3D surface offsets,
volumetric regularity or analysis. No constructed solid or field space.

## Checks and replay

Run `cargo test --profile iter --test concentric_fronts --test edge_offset_clearance`.
At least 50 seeded noncircular ellipses with rational weights, reversed
rotated/translated/scaled copies, exact circle and polygon corners, invalid
inputs and clearance, and the known straight entry section. The fixture
uses the stored quantized and retiled opening, not an ideal unquantized
sketch or the full crossing. Independent analytical ellipse support checks
are diagnostics alongside whole-domain certificates.

Use the [previous experiment's Python paths](../../scripts/experiments/periodic_turn/README.md)
and retiled `T/feature.json` to regenerate the test controls. Do not run
Python with assertions disabled. Exact full-face control boxes for every
other native boundary region meeting Y = −20 mm are checked against the
opening envelope in X,Z with both fronts allowed to advance. No history or
CAD file change. The example uses a nominal 0.4 mm pitch, without flow,
bead or printer assumptions. The scratch CSV is a diagnostic listing of
rational homogeneous control rows; not a job or a production interchange.

```bash
python3 tests/references/concentric_section.py "$T/feature.json" > /tmp/section.txt
cmp /tmp/section.txt tests/references/concentric_section.txt
cargo run --profile iter --example concentric_section > /tmp/fronts.csv
MPLBACKEND=Agg python3 tests/references/concentric_readback.py /tmp/fronts.csv
```

The reader evaluates the exported curves independently and checks selected
points against all candidate original cubics via stationary roots of squared
distance. This numerical readback and the PNG/PDF are not the certificate.
