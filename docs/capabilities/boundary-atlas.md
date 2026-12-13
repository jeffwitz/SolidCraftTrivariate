# Boundary to a history-free trivariate atlas

**Capability S7.4, experimental.** Import the evaluated boundary only.
No operation recognition, feature replay or source sketch is required.
A future native-file reader can supply the same boundary information
(currently FreeCAD Part objects). Dutchman CAD is not integrated yet.

## Direct chart

A single closed solid must already have the incidence graph of a cube.
Each quad is a straight-sided planar face or an untrimmed single-span
polynomial tensor B-spline of degree at most two in each direction.
The latter requires four isoparametric trims, checked numerically on
their UV poles in physical coordinates. The full patch corners must
match the face vertices. Source tolerance must not exceed APPROX.
Axis labels come from graph distance to a vertex and its three neighbors.
A positive corner frame fixes orientation. Shared controls must coincide
after quantization to QUANTUM. Curved edges and opposite faces need not
be translates. Rational weights, split sides and incompatible traces
require further work.

On the boundary of the Q2 lattice, store each coefficient once.
The trivariate Coons extension is the inclusion-exclusion sum of three
linear endpoint projections. At the middle control this gives half the
sum of six face controls minus one quarter of the twelve edge controls
plus one eighth of the eight corners. The common homogeneous scale keeps
this operation exact on quantized data.

For the resulting map F, let A contain the three edge chords at the
origin. Cramer's rule with integer products checks every Bernstein
control of each column of I minus inverse(A) times DF in the vector
1-norm. A strict upper bound below one implies injectivity by integrating
along the segment between any two parameters. Failure is inconclusive.
Rust independently checks structure, incidence and regularity. Readback
must pass two directional OCCT material differences within source area
times (OCCT tolerance + QUANTUM). These are numerical STEP checks, not a
certified fit to arbitrary input. Refusals publish no atlas.

## Reproduce

Use the [optional FreeCAD environment](step-inventory.md) for Python.
Use new output paths. The original source is only needed for conversion.

```sh
cargo build --locked --profile iter --example step_atlas
python3 tools/step/boundary_atlas.py part.step atlas
target/iter/examples/step_atlas atlas/body.json result.json job.json
python3 tools/step/check_boundary_atlas.py
```

The existing native_nurbs_body_v1 body is in world coordinates (mm).
Use solidcraft_mechanical_job_v1 with feature selectors face-0, face-1
etc. in OCCT face order recorded in audit.json. Their identity is local
to that import. The Rust example runs certified polynomial Q2 at h0.
The STEP digest scopes the parent. There is no new history format.
The desktop and later feature attachment are still open.

Seed 0x5E74 generates 50 warped shells with common curved traces,
translations, axis permutations and rescaling. With normalized coordinates
u,v the shared vertical shear cancels from the thickness. A perturbation
b of the top central pole adds b times 4u(1-u)v(1-v), of mean b/9.
After deleting each STEP, check integrated volume against XY(H+b/9)
(relative 1e-10) and algebraic residual below 1e-8. Refuse a cylinder,
a perforated stock and a strongly bulging map outside the injectivity
bound. This checks solvability and volume, not stress accuracy.

## Multiblock segmentation experiment

```sh
python3 tools/step/atlas_surface.py part.step surface --deflection 0.1
cli initialize --input surface/surface.obj --output chart.dc --reconstruct
cli export --input chart.dc --format nlr --output mesh.nlr
```

The closed oriented OBJ and zero-based triangle-to-face table are
segmentation inputs only. Open seams and degenerate edges are refused.
The table applies before external remeshing. Never apply it by index to
a remeshed result. Triangle coordinates are not the trivariate geometry.

External tools evaluated locally, with no copied source, linking or
binary distribution:

- [DualCube](https://github.com/tue-alga/DualCube/tree/2e2ee9ccc157c2d997c940461283b99b049d9a86),
  MIT, copyright 2025–2026 Maxim Snoep. Build with cargo build --locked
  --release -p cli in the separate checkout. Retain the copyright and
  license text if redistributing upstream software.
- For genus one only in this experiment, set TETGEN_EXECUTABLE to the
  external TetGen executable. Ubuntu noble tetgen and libtet1.5
  1.5.0-5build1, AGPL-3.0-or-later, copyright 2002–2013 Hang Si.
  Keep these separate from the MIT project and review any distribution
  separately.

Observed complete surface layouts for a box, warped shell, B-spline
pocket, perforated plate and torus. Without TetGen the last two wrote
files with polycube=false. Check the summary even on exit zero.
A sphere stopped at the intake degenerate edge check. The plate NLR
topology reports zero volume blocks. A complete layout alone does not
prove CAD edge alignment or provide a simulation mesh. Next recover
CAD trace correspondence, quantize and partition the layout into
volume charts and certify shared interfaces before assembly.
