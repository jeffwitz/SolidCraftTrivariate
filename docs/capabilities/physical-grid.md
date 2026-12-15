# Physical C¹ splines integrated on the native atlas

**Capability. Automatic native profile.** Use a single quadratic Cartesian B-spline
space restricted to the solid. Keep the native rational geometry, face
selections and certification. This is an immersed displacement space with
fitted quadrature. The CAD stays unchanged. Stress comes directly from the displacement
derivative. See the [mathematical reference](../rtd/reference/cad-to-iga.rst)
and [engineering checks](../reviews/physical-grid.md).

## Selection and reproduction of the default

For a complete `native_feature_v1` input, the common driver selects
`physical_q2_c1` on the implicit Rust path at h0. The desktop certified
profile makes the same choice for automatic continuity. Certification
and history replay run in Rust. Assembly and sparse solution require
NumPy and SciPy. A new detached study proposes q12. Existing studies
keep their order. The grid tries 21 intervals on the longest axis, then
decreases the count until the base-paired full lattice has at most
5,500 independent scalar coefficients. This is a cost limit, not a
resolution guarantee. The job order controls volume and face integration.

```sh
cargo build --release --locked --offline --example physical-grid-cells --example solve_polynomial_native
D=docs/results/tutorial-pocket
python3 scripts/solve_native.py --engine rust --model "$D/feature.json" --job "$D/job.json" --output build/physical-pocket
PYTHONPATH=scripts:scripts/experiments OPENBLAS_NUM_THREADS=1 python3 -m unittest discover -s tests -p 'test_physical*.py'
```

Use a fresh output directory. Inspect `commands.json` and `result.json`.
Before assembly, unsupported load or support patterns, q below four or an
incompatible clamp plane select the fitted route with an explicit reason.
An invalid history, failed certificate, integration, factorization or
equilibrium check stops the study. A changed input hash prevents export.
No automatic retry after a numerical failure.

Use `--no-auto-continuity` for fitted C⁰ or explicitly specify
`--field certified-polynomial-q2-c0 --auto-continuity` without `--desktop`
for the fitted selective study. Explicit h refinement, custom subdivisions,
tensor-only integration and stiffness export retain fitted semantics.
`SCT_PHYSICAL_GRID=off` disables the physical choice. Existing explicit
CLI modes and external engines keep their separate contracts.

## Reason for the change

On a fitted chart the physical gradient contains the product of a displacement
derivative and the inverse of the geometric derivative. A tiny singular value
amplifies any mismatch in the thin direction. Matching a finite set of face
jets, reducing an average traction jump and integrating an integrable
singularity can all leave this mechanism active.

Write the displacement directly as a sum of physical splines times vector
coefficients. In the stiffness integral each native chart supplies the
physical point and positive volume measure. The gradient of a spline uses
only the orthonormal frame and reciprocal physical grid pitches. A zero
Jacobian on a certified boundary never requires a geometric inverse in the
field evaluation. On a bounded solid these restricted splines have bounded
gradients and belong to H¹. Simple knots give C¹ across the grid. A single
physical gradient and homogeneous Hooke law give a single stress at a point,
including across artificial chart interfaces. This does not resolve a
physical stress singularity or guarantee that a smooth field is accurate.

## Admission

* One connected, geometrically valid native solid, positive weights,
  degree 1 through 4 per axis. The Rust helper validates structure and
  calls certified_spans. Require a complete tensor partition per parent
  and matching oriented analysis faces. The source must already have
  correct material coverage and no self-intersection.
* One homogeneous isotropic displacement job with empty refinement steps,
  one full three-component clamp on a complete planar base bounding the
  control hull, and one nonzero constant traction on a different whole
  feature. No partial selectors. The base normal and first base tangent
  define the right-handed grid frame. The longest side of the projected
  control box receives the requested count. Round the other counts in
  proportion, at least three. Fixed-grid comparison runs supply the count explicitly.
* Reject missing planes, other full faces on that plane, missing boundary
  coverage, nonpositive interior measures, missing extension stencils,
  unsupported partitions, failing factorization, force imbalance or
  relative projected residual above 1e-8. Plane and grid checks use
  relative numerical allowances of 1e-10 of box size and 1e-9 of grid
  pitch. No CAD tolerance change.

## Small supports and integration

For each cardinal spline integrate its nonnegative value over the material
and divide by its integral over the grid box. Keep coefficients with at
least 1% support by default. For the others in the sampled region and its
one-cell halo, use the nearest complete strong 3×3×3 coefficient stencils
within four grid steps. Apply tensor quadratic extrapolation to the index
sequences. For example, coefficients reproducing the physical monomial
x² on a unit grid are (i−1/2)²−1/4. The sequences are quadratic in the
index, so this extension preserves tensor quadratics. Combine equidistant
stencils with weights proportional to squared center support fraction
divided by squared extrapolation row norm. This acts on the trial and test
space before assembly. At the base the two cardinal values are both 1/2.
Opposite coefficients therefore enforce the homogeneous trace, including
after extension.

This adapts the polynomial extension principle of Burman, Hansbo, Larson
and Larsson, [Extension Operators for Trimmed Spline Spaces](https://arxiv.org/abs/2205.06543).
The mass rule, ties and distance cutoff are engineering choices. The
stability proof in that paper does not automatically cover these choices.

Integrate each rational span by positive composite tensor Gauss rules.
Estimate panel counts by lengths of mapped parameter lines in grid units.
Accumulate moments through tensor degree four in each physical voxel.
Products of spline gradients lie in that space on each voxel. Contract
the moments with the existing elasticity integrand. This compression
preserves the sampled operator. The quadrature itself is approximate:
panels do not split exactly at every physical knot plane. A per-voxel
sample weight sum is not an exact material fraction. Check quadrature
sensitivity on the field as well as on energy. Load order is the larger
of job order and volume order. Solve the reduced system by sparse LU.

## Reproducing the separate fixed-grid comparisons

Use a study directory D with feature.json and job.json. No prior displacement
solution is required. Use NumPy and SciPy, scikit-fem for the optional local
test, Python VTK for export and the external FieldCraft CLI for the archive.

```sh
export PYTHONPATH=scripts:scripts/experiments OPENBLAS_NUM_THREADS=1
cargo build --release --lib
rustc --edition 2021 scripts/experiments/physical_grid_cells.rs -L dependency=target/release/deps \
  --extern solidcraft_trivariate=target/release/libsolidcraft_trivariate.rlib -o target/physical-grid-cells
python3 -m unittest discover -s tests -p test_physical_grid.py
python3 -m unittest discover -s tests -p test_trace_submodel.py
for q in 9 12; do
  python3 scripts/experiments/physical_grid.py "$D" 21 "$q"
done
python3 scripts/experiments/physical_grid_check.py "$D" grid21q12
python3 scripts/experiments/physical_grid_export.py "$D/grid21q12.json" \
  --compare "$D/grid21q9.json" --fieldcraft-cli "$FIELDCRAFT_CLI"
```

The optional --center X Y Z is for the existing +Z loaded planar submodel
only. Verify the entire test box is in the material. The optional --compare
assumes identical physical solids and loads. It evaluates each candidate
on the first study's physical VTU points. Keep distinct trial folders
when changing the support threshold. Input hashes prevent stale exports.

## Limits

Cracks, discontinuous materials, contact and general support surfaces are
outside this profile. A grid too coarse to separate two nearby sheets can
couple their displacements across a void. Connectivity of the whole body
does not guarantee local resolution. A sub-grid feature can also escape
quadrature. The extension threshold may change the discrete space when a
support lies near the cutoff. Check scale, grid and integration sensitivity
before using engineering peaks. Reordering the base faces can rotate the
grid. No universal conditioning, pointwise accuracy or convergence claim.

## Optional transverse THB refinement

Request `--thb-levels 1` through `--thb-levels 6` on the implicit Rust
native profile of `scripts/solve_native.py`. This is a maximum local
depth. It cannot be combined with a fitted field, uniform subdivisions,
stiffness export or disabled automatic continuity. A request outside the
admitted class stops the calculation, including a rejected preflight.
The default grid is unchanged. No new CAD or job format is required.

The same admission rules apply, with at least one sampled concave free
wall swept along an in-plane grid direction. Use projected control-net
constancy to identify candidate directions, sampled three-point curvature
and the native outward normal to identify bends. Prefer the family of
strips with the larger sum of sampled turning angles. The projection
screen uses 1e-9 of the smallest base pitch. This is a marking heuristic,
not a new geometric certificate. Segmentation, the choice of base tangent
and under-sampling can affect the marks. General nonaligned sweeps,
sharp edges without curved walls and a posteriori error control are outside
the refinement contract.

* Halve both transverse pitches. Inside the preceding region select
  centres within 2.4 grid steps of a marker. From the third subdivision
  retain markers where the smaller transverse pitch times curvature
  exceeds 0.12. Mark the first two layers next to the clamp together.
  The axial pitch is unchanged. Refuse an empty hierarchy or over
  80,000 background leaves, including void leaves.
* Use [THB truncation](https://doi.org/10.1016/j.cagd.2012.03.025)
  on the box. For every admitted fine basis replace its row in the
  refined extraction by a new independent coefficient. Discard coarse
  functions fully covered by the next region. Verify partition of unity.
  Value, physical gradient and elastic stiffness use this same extraction.
  The hierarchy is an analysis artifact and does not change any native map.
* For this variant, retain independent sites from a weighted support
  fraction of 0.001. Estimate the fraction by quadrature on the truncated
  basis. Extend weaker active rows from up to 24 nearest resolved sites
  by inverse-fourth-distance weighted affine least squares in base-grid
  units. Treat fractions at most 1e-15 without load as inactive, except
  for required clamp pairs. Reject a nearest donor beyond four steps,
  lost affine reproduction, or an unpaired clamp trace. Opposite
  coefficients at each scale enforce the clamp. The extension aims at
  affine reproduction, a weaker condition than the fixed grid's quadratic
  rule. It can couple material across a thin gap.
* Use the existing certified integration domains. A pilot lattice
  estimates speed in local leaf units and distributes composite Gauss
  panels along each parameter. Accumulate Q4 physical moments per leaf.
  Quadrature includes only interior volume nodes and uses no inverse
  chart Jacobian for field gradients. These panels do not integrate all
  background knot crossings exactly. Check order sensitivity at fixed
  extension. Check residual and force balance below 1e-8 separately.
* SciPy SuperLU is the default direct solver. Explicit
  `SCT_THB_DIRECT=mkl` requires a separately installed LP64
  `libmkl_rt.so.3`. The library is not bundled. The result records
  the selected solver, requested depth, actual marked regions, frame,
  coefficients, leaf count, free components and sample count. Use
  `physical_desktop.read_checked` for repeated evaluation. The uniform
  h level in the result does not count THB levels.

The generated test uses 50 seeded swept parabolic walls and 50 translated,
axis-permuted and scaled counterparts. Check analytic volume, loaded area,
reaction, clamp trace, normalized energy and unchanged inputs. A multilevel
basis test checks affine reproduction and compares random fields and stresses
across level changes. Check missing bends, invalid depths, non-nesting and
preflight refusal. The separate crossed-solid study checks localization.
