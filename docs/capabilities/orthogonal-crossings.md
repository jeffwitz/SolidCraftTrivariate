# Shared orthogonal crossings · Rust library

Kind: Capability. Opt-in `NativeFeature::compile_orthogonal_crossing`.
Implements the [U0](../decisions/2026-12-20-single-compiled-volume.md)
construction test for a different intersection topology. Not a port of
the cubic crossing, a host command or a new format.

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
