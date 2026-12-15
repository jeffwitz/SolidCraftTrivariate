# Physical C¹ splines integrated on the native atlas

**Capability. Offline experiment.** Use a single quadratic Cartesian B-spline
space restricted to the solid. Keep the native rational geometry, face
selections and certification. This is an immersed displacement space with
fitted quadrature. No alteration of the CAD, stress recovery or change to
desktop defaults. See the [engineering checks](../reviews/physical-grid.md).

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
  proportion, at least three. Counts and volume order are explicit.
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

## Reproduction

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
