# STEP to native straight extrusion

**Capability S7.3, optional command-line prototype.** Reconstruct a single
prism from its boundary, without the original sketch, metadata or operation
history. The first implementation uses the same [reader and dependencies
as S7.1](step-inventory.md). Neither FreeCAD nor OCCT is bundled or linked
into the native kernel. No new document schema or plugin action is added.

## Admitted geometry

One valid solid with one closed shell. Two single planar cap faces bound
a straight extrusion. The outer loop is polygonal. Inner loops may be
polygons or complete circular bores. Each wall must meet both caps along
one corresponding edge each, with unsplit axial line generators. Alternatively, one circular wall may run from the opening cap to an
interior planar disk on otherwise plain stock accepted by the native
single-parent pocket operator. Both circles must be complete, coaxial
and equal in radius. The opposite cap defines local z = 0. The floor
and side wall have distinct source face mappings.

The optional reader also checks B-spline representations. Planar
candidates require coplanar poles. Linear edges need ordered collinear
poles. For circular edges three points propose a center and radius.
Check every quadratic Bezier arc using the Bernstein coefficients of
w² (|P-C|² - r²), divided by r times the minimum weight squared.
For cylindrical supports require a quadratic section with this same
check and a translated second row with identical weights, linear in
the axial direction. These floating-point tests do not recognize
general trimmed or fitted freeform surfaces.
The native ring planner must also accept the reconstructed section.

The inspector selects the first complete compatible cap pair. A box can
have several equally valid extrusion directions. The normal points from
the first cap into the body. A longest outside edge determines the local
x direction. The projected bounding rectangle starts at local (0,0).
Rotation and translation of the file do not require a preferred world
axis. Symmetric shapes can change local frame on re-export.

## Reproduce

From the repository root, use a Python environment with FreeCAD and Part
available. Supply a new directory and a trusted STEP file.

```sh
cargo build --locked --profile iter --example step_section --example solve_polynomial_native
python3 tools/step/reconstruct_prism.py plate.step imported
python3 tools/step/check_reconstruction.py
```

The Python inspector passes only the measured height, oriented section
geometry and source identities to the Rust example. The example uses
the existing sketch quantizer, exact rational quarter arcs, ring planner
and native feature replay. It requires the replayed and saved bodies
to agree. The directory is published only after the comparison succeeds.

- **feature.json** is a reusable native definition in local coordinates.
  Its root is a reconstructed section. It does not claim to recover the
  original author's design intent. The STEP is no longer needed for replay.
- **revision.sha256** identifies this native revision.
- **local.step** comes from the regenerated NURBS parents. **world.step**
  places this result back in the imported frame.
- **audit.json** records the source digest, reader versions, local-to-world
  homogeneous matrix (row-major), parent count and OCCT volume checks.
  Zero-based indices in the imported solid's Faces array map to indices
  in this revision's boundary_regions array, including split walls. These
  are import-local references, not persistent STEP entity numbers. Do not
  reuse them after editing, healing or reimporting a different document.

For a reconstructed plate with a single circular hole, apply a 0.25 mm
equal-setback chamfer to the local upper rim in a new revision.

```sh
target/iter/examples/step_section --chamfer imported/feature.json edited import-hole1 250000
```

For a single blind pocket, replace the depth with 3 mm instead.

```sh
target/iter/examples/step_section --depth imported/feature.json edited import-pocket 3000000
```

The last argument is in nanometres. This edit writes the local model,
revision and local STEP only. Use the original placement to interpret
local axes, load directions and the edited result.

## Checks and limits

The support and edge comparisons use the imported OCCT tolerance. Refuse
a reported tolerance larger than APPROX. Construction is exact on the
accepted quantized input (QUANTUM). Native replay, closed valid STEP
readback, complete face coverage and numerical OCCT material checks
are separate requirements. Default OCCT mass integration can underresolve rational surfaces.
Keep both raw readings. For B-spline sources compute the reference
volume from polygon areas and circular cuts. Integrate the native volume
and first moments directly on extracted Bezier maps with tensor Gauss
order 16. Transform the centroid into world coordinates. Sum the
absolute volume difference and the
two directional Boolean difference volumes. The budget in cubic mm is
source area times (reader tolerance + QUANTUM). This is a numerical
rejection criterion, **not** a certified Hausdorff bound or a proof of
global injectivity. There is no silent mesh fallback.

The seeded check (0x5E72) uses 50 translated, axis-permuted and scaled
FreeCAD plates with a through cylinder. It checks analytical volume to
relative 1e-7, world centroid to 1e-5 mm, complete boundary attribution
and refusal to overwrite outputs. A box, polygonal through cut, two
circular bores and an L profile are also tested with transformed copies.
Seed 0x5E73 adds 50 transformed blind pockets alternating analytic
and B-spline STEP. Tapered B-spline pockets, enclosed spherical voids
and cones must refuse. A separate 20 × 16 × 8 mm B-spline plate with
a radius 2 mm pocket is replayed without the source and solved before
and after changing depth from 4 to 3 mm. Check five parents, volume,
all three support reactions and relative residual at 1e-8.

The edit regression removes the input STEP before adding the chamfer.
Both revisions are solved with the certified polynomial Q2 profile,
unit axial traction on the remaining flat end and zero Poisson ratio.
Check volume and reaction against cylinder and frustum formulas, plus
uniform axial energy on the plain plate (relative 1e-8). Require a
relative algebraic residual below 1e-8. These checks do not certify local
stress accuracy or mechanical admission for every accepted shape.
