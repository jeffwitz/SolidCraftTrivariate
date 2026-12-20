# Certified straight sweeps from the design recipe

**Capability.** For raw sketches and unmigrated features: disposable
integration and field charts, not new editable parents or a new format.
For [compiled features](canonical-sweeps.md), bypass this disposable planner:
verify the revision, extract its native parents, then use the same field.

For a disposable view, `analysis_recipe::prepare` consumes the **whole**
untreated `sketch_layers_v2` in its sketch frame. For native studies require
successful immutable history replay, exact stored body agreement and no
later steps, caps or edits. A recipe with a later operation is not its prefix.
No host or external B-rep matching is implied by a raw recipe.

## Admission and proof

* Positive decimal height (parsed exactly), integral polygon or clamped
  homogeneous integer [rails](analysis-rails.md), closed, with distinct
  source identities. Clock ratio bound four, 32 charts per entity. Propagate
  oriented original knot intervals through the inverse fractional clock.
* Uncut stock: certify a strict single polar turn about the station mean.
  Split every chart into 2, 4, 6 or 8 pieces. Use a common endpoint gauge,
  then the [collar and core proof](analysis-pocket.md) with the sketch as
  its external wall. The degree argument now uses **just that** simple
  boundary of degree one. There is no collapsed centre, implicit void or
  assumption of circularity. A positive homogeneous gauge cancels in the
  core. The ruled collar is certified separately.
* Alternatively accept one top removal, through or blind. Apply the full
  [convex stock and annular proof](analysis-annulus.md), including exact
  correspondence and orientation. For positive floor require even incidence,
  continuation below the floor as an internal interface and a certified
  [disk](analysis-pocket.md). No blind-floor wall load on that continuation.
* Choose the first uniform count from 4 through 16 placing the floor exactly;
  never snap a design station. On closed **original** cubes require a rational
  positive lower bound on det J and upper bound 50 on the spectral condition
  number via `exact::sweep`. Require exact homogeneous trace agreement. No
  geometric tolerance, invented boundary or approximate branch. Exactness is
  relative to the stored input, not a claim about a pre-quantization sketch.
* The first complete proof within 4096 elements wins. A job limit can
  refuse the resulting view, never influence the chosen partition. A
  failed search is indeterminate, not evidence that the CAD is invalid.
  Unsupported class, malformed cycle, duplicate lineage, lost polar order,
  advanced history or budget exhaustion emits no columns. The private
  `physical-grid-cells --recipe` stream is not a persistent representation.

## Reproduction

Build `cargo build --release --locked --offline --example physical-grid-cells`.
Use `SCT_SWEEP_FULL=1 OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -p test_recipe_sweep.py`
for the full 60 seeded instances (omit the flag for three). Named curves and
transformed variants include the published cylinder dimensions, embedded
perforated plate, isolated spline cut and blind variants. Read back complete
incidence, source intervals, closed-cell bounds and independent volume by
Green products or known area. Numerical Jacobian checks are diagnostics,
not the certificate. No mechanical accuracy claim from these tests.

## Trial and test space

The Python readback in `scripts/native_analysis/recipe_space.py` first
pairs the original complete homogeneous nets with orientation. It chooses
a common section degree at least the largest chart degree and at least four
(solid) or five (removal). At most six, at most 7000 section control slots
summed over the elements. Elevate in homogeneous coordinates with shared
exact operators. Use these positive weights for the rational Bernstein
section space, so physical affine functions are in the span. Global IDs
come from paired traces, never coincident control points. Vertical faces
are C⁰. Degree three along the sweep; on equal chart, equal step joins
identify the two inner neighbors with the adjacent element and place the
shared endpoint at their midpoint. Equal axial derivatives are physical
because the transverse map is unchanged and z is orthogonal and affine.
At a floor station use a single shared value, even on the continuing ring.
No extra derivative condition crosses the cut. The local extraction is
invertible, and every global unknown occurs. This is neither all-face C¹
nor THB. The geometry certificates do not bound solution error.

`scripts/native_analysis/recipe_elastic.py` factors the tensor quadrature,
assembles 3D homogeneous isotropic elasticity, and eliminates homogeneous
supports. SciPy sparse direct or optional LP64 MKL. Order must exceed the
section degree. Require a finite relative free residual ≤ 1e-8. Read back
the derivative on the requested side; no nodal averaging. Run the same
unittest command with `-p test_recipe_space.py` to check arbitrary fields,
affine reproduction and failures; Python dependencies: NumPy, SciPy, gmpy2.

## Automatic preparation policy

At automatic Rust h0 the common driver tries this construction first, also
for the certified desktop with automatic continuity. Keep the existing
unrefined v1 displacement job: no plan steps, one full `start` clamp,
one constant `end` traction on the upper land, q8–32, finite isotropic
material. Not the floor or an internal continuation. Check whole native
history and body before accepting a new integration atlas. Inputs are
hashed before construction, checked again before saving and at export.

For native input, unsupported geometry, absent gmpy2, field budget or
unsupported load class before assembly leaves the existing physical and
fitted preflight decisions intact. `--preparation recipe` or
`--preparation immersed` requires one profile; an unedited **raw** sketch
requires the former even with `auto`. Invalid native replay, mismatched
interfaces, a solver failure or changed input never triggers another solve.
Explicit THB, h refinement, custom subdivisions, tensor mode, matrix export,
non-automatic fields and other engines keep their existing meaning. No
host edit, storage change, new schema or fallback to a tessellated solid.

Check `field_basis=recipe_rational_axial_c1`, `degree`, `c1_faces`,
`c0_only_faces` and `relative_residual` in `result.json`. Look for
`native_sweep_spans` on compiled features or `recipe_columns` otherwise.
The counts are for analysis faces, not parent faces. A parent jump or
an immersed local residual is not defined on this view. The archive and
VTU reader keep one-sided stress. An immersed result can carry a
`recipe_unavailable` reason. See [analytical checks](../results/sweep-oracles.md).

Build `physical-grid-cells`, `native_mechanics_witness` and
`solve_polynomial_native` as release examples; use `python -m unittest
discover -s tests -p test_recipe_default.py` for automatic, forced,
unsupported and failed routes, including VTU export when VTK is present.
