# Shared orthogonal crossings · Rust library

Kind: Capability. Opt-in `NativeFeature::compile_orthogonal_crossing`.
Implements the [U0](../decisions/2026-12-20-single-compiled-volume.md)
construction test for a different intersection topology. Not a port of
the cubic crossing, a host command or a new format. This page covers the
affine case. For curved longitudinal edges the same call uses the stricter
[graph crossing contract](graph-crossings.md); the Q2 checks below do not
qualify those non-affine maps.

## Input and refusals

* Existing section recipe: positive extrusion, rectangular outline, one or
  more full-height rectangular removals with disjoint closures, strictly
  inside the stock. Each edge is one affine span, with distinct source
  entities, no treatments and a unique contour. Exact on quantized inputs.
* One `TransverseProfileRequest`: rectangular blind cut on an identified
  exterior wall. Its plane, outward normal and semantic attachment must
  agree. Its width and height are strictly inset. All rectangles are parallel
  to the stock axes in their planes. Each through cut must overlap this
  cut in positive volume. A partial crossing is allowed. No coincident
  cutter walls, tangency, missing floor or exit through the stock.
* Work in the extrusion sketch frame. The side normal fixes a proper
  orthonormal basis; no fixed world side, winding, loop order, sizes or
  names. Only exact rational input and representable native coefficients.
  The original extrusion is along local +Z; rotate the sketch frame with the
  solid. Refuse more than 4,096 event boxes (including void), missing or
  duplicate identities, height or depth off `QUANTUM`, and overflow.

## Geometry and regularity

Every design plane delimits exact intervals. On each open product of
intervals every Boolean predicate is constant. Emit just the material,
packing each connected vertical run into a single degree-one NURBS parent.
Knot spans are not parents. Shared traces, opposite orientations and
complete boundary ownership are checked on the actual stored data. Compare
all eight extracted homogeneous controls per cell with the certified corner
net in the same gauge. Record the sketch parameter axis explicitly: both
face tangents are affine, so shape alone cannot identify that axis.
For each closed unit span the Jacobian is a rotation times a positive
diagonal. Require max/min length ≤ 50. Neither a small volume nor a failed
bound establishes a singularity. Analysis is separate: exercise the
existing fitted polynomial Q2 path, not the dedicated cubic THB solver.

The existing `native_feature_v1` records the full ordered section and the single typed
lateral request. Its edit describes the global cut, not the delta of a
later dimension change. The section alone is not a certified intermediate
body. No plan is stored for that prefix.
Recompile and compare the entire revision on reopen. Only a height or
lateral-depth change preserving station order, parent and fine incidence,
orientations and owners is supported. Refuse atomically, never switch
engines or replan an unsupported edit. No retirement of another route.

## Qualification

Seeded Rust generator: at least 50 original designs plus translated,
rotated and rescaled copies. Include multiple wells, partial intersections,
all entry directions, independent material and boundary checks, strict
bounds, oriented incidence, immutable refusal, dimension round trips,
STEP and a mechanical resultant check. Reject near-miss support, geometry,
quality, replay and identity cases. This is not a refusal-rate, cost or
local stress study. Desktop and broad migration gates remain separate.

### Replay and independent checks

```sh
cargo test --locked --offline --release --test orthogonal_crossings \
  --test transverse_profile_history --test canonical_sweeps
```

The integer lattice oracle reads adjacent control nets directly and accounts
for material and oriented exposed tiles. For mechanics, load the end face
and the remaining blind floor separately at 1 MPa. Compute the latter's
area from the sketch by subtracting only wells open at the depth plane.
A single design selection must load every disconnected piece exactly once.
Check the integrated volume and all three force and reaction components.

A third load is an affine patch test. With zero Poisson ratio, fix the
bottom, apply −1 MPa along Z at the top and apply opposite vertical
tractions to the horizontal walls inside the side cut (down on the lower,
up on the upper). The exact displacement is `(0, 0, −z/E)` and the strain
energy is `volume / (2 E)` in N·mm. Check each Q2 nodal coefficient of
every span, including the split floor case. This smooth manufactured field
does not resolve stress concentrations for the other loads.

Use the existing Open CASCADE executable for the **separate** exchange test:

```sh
mkdir -p build
c++ -std=c++17 -isystem /usr/include/opencascade tests/references/compiled_sweep_step.cpp \
  -o build/sweep-occt -lTKSTEP -lTKXSBase -lTKTopAlgo -lTKBRep -lTKG3d -lTKMath -lTKernel
SCT_SWEEP_OCCT="$PWD/build/sweep-occt" cargo test --locked --offline --release \
  --test orthogonal_crossings -- --ignored --exact exchange::occt_orthogonal_crossings
```

Reopen before export. Require one valid solid with one shell, without
repair. Compare volume and centroid to signed box moments including pairwise
cutter overlaps. The three examples and two dimension edits are each tested
in five placements. Skipping the ignored test is **not** a STEP readback.
