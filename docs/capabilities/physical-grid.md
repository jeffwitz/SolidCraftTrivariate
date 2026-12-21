# Physical C¹ splines integrated on the native atlas

**Capability. Immersed native profile.** Use a single quadratic Cartesian B-spline
space restricted to the solid. Keep the native rational geometry, face
selections and certification. This is an immersed displacement space with
fitted quadrature. The CAD stays unchanged. Stress comes directly from the displacement
derivative. See the [mathematical reference](../rtd/reference/physical-splines.rst)
and [engineering checks](../reviews/physical-grid.md). The
[field identifiers](../rtd/how-to/check-field-contract.rst)
distinguish this option from isoparametric and selective fitted studies.

For the optional direct two-cut constructor, see [integration across
partial interfaces](mixed-physical.md). It exercises this physical
displacement space without rectangular closure.

## Selection and reproduction of the immersed profile

At automatic Rust h0 (including the desktop), an admitted
[certified straight sweep](recipe-sweep.md) now takes priority. For a
complete `native_feature_v1` outside that profile the common driver tries
`physical_q2_c1` as before. Use `--preparation immersed` to require this
control at h0. Explicit THB requests stay on the physical route. Certification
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
`SCT_PHYSICAL_GRID=off` disables both automatic choices. Existing explicit
CLI modes and external engines keep their separate contracts.

## Equilibrium on the saved field

The common physical driver evaluates the same diagnostic for uniform splines,
transverse THB and adaptive THB with a homogeneous material, zero body force,
a planar full clamp and one constant traction. Retain the native maps and
the accepted solution, including any final requested-order pass. A rejected
proposal never supplies the saved field.

For each Cartesian leaf K use its minimum pitch h and compute
`h² ∫ |div σ|² dV + h ∫ |σn − t|² dA`. Reuse the assembled physical
moments in the material. Evaluate prescribed tractions on loaded and free
surfaces, excluding the clamp, at fixed five-point Gauss stations per panel
and direction. Panel counts follow the base grid. This sampling may miss
a thin boundary layer. A single physical C¹ displacement field and homogeneous
material give equal stresses across internal interfaces. General fitted C⁰
or heterogeneous solutions would require additional flux terms.

In `result.json`, `equilibrium_indicator.volume_squared` and
`natural_squared` are the two sums in N²/mm. Divide the total by twice
Young's modulus times strain energy and take the square root to obtain
`indicator`. The dimensionless contributions in `equilibrium_leaf` use the
same denominator and combine in quadrature. Rows use Cartesian order
(last index fastest) within each level, coarsest level first. Transverse
columns expand along the axial direction before indexing. Invalid energy
or nonfinite diagnostics fail explicitly. Reject inconsistent counts or
norms on display. The global indicator measures equilibrium defects. It is
neither the linear system residual nor a bound on local stress error.
No geometric tolerance, regularity mode or extra solve is introduced.

Run `PYTHONPATH=scripts:scripts/experiments OPENBLAS_NUM_THREADS=1 python3 -m unittest discover -s tests -p 'test_physical*.py'`.
The tests exercise 50 rational prism cases and 50 transformed cases per
THB route. Independent checks use a constant uniaxial stress and a quadratic
field with a prescribed traction mismatch. Include invalid contributions,
a rejected refinement and a stale job in the regression checks.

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
* The common driver [selects the direct solver](#direct-solver-and-budget-screening)
  before loading a model. The result records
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

## Automatic physical THB refinement

**Capability. Opt in on the implicit native Rust profile.** Keep the
original model, job, quadrature order, complete clamp, constant traction
and single homogeneous material. The input and geometry refusal rules
above still apply. The desktop default and the existing transverse-only
command stay unchanged. No reference field, probe location or target
stress enters marking.

```bash
python3 scripts/solve_native.py --model feature.json --job job.json \
  --engine rust --adaptive-thb --thb-levels 5 --max-dofs 90000 --output run
```

The optional depth limit ranges from one to six, with five as default.
The optional budget counts free displacement **components**, with 90,000
as default. Explicit THB never falls back to another space. Uniform h,
stiffness export, alternative engines and a forced fitted field conflict
with this request.

1. Prefer the swept-wall detector above. Start with up to two transverse
   splits. When building the third, also retain the existing curvature
   band. Later splits refine all three axes locally. Without an eligible
   bend, start with a spatial pilot. In the support frame, thin the
   surface samples to one per eighth of the shortest base pitch. Search
   up to 64 neighbours within 0.8 pitches for normal dot products below
   0.85 or a change of load status. Include the quarter-pitch strip
   bordering the clamp. Add one layer of neighbours. This heuristically
   detects folds, closely spaced sheets and boundary transitions. A
   geometric hint establishes neither the presence of a stress
   concentration nor a proof of resolution.
2. For marking, solve with volume order min(6, requested order) and the original face
   load order. Rank leaves by the integrated squared divergence of stress
   times the shortest leaf pitch squared plus squared natural traction
   mismatch times that pitch. Reuse moments through Q4 for the volume.
   For the indicator, use fixed five-point Gauss rules per direction on
   face panels sized by the initial physical grid. Exclude the clamp.
   Zero prescribed traction applies on unloaded natural faces. Physical
   C¹ continuity and the single material remove internal traction jumps.
   See the [derivation](../rtd/reference/physical-splines.rst#place-the-next-functions-without-a-reference-solution).
3. Take the smallest descending prefix carrying at least half the sum,
   breaking ties by leaf order. Add one neighbour layer at that level,
   restrict to its active domain, close clamp pairs and retain all
   existing marks. Truncate coarse basis functions against fully supported
   finer functions. Geometry, quadrature panels and spline supports remain
   separate. The split factors and marked parent cells are stored beside
   the coefficients for exact reconstruction of this discrete hierarchy.
4. Record the square root of the total divided by twice Young's modulus
   times strain energy, with the entire ratio under the root. Stop for
   this normalized indicator below 1e-8 or, after a previous solve, at
   indicator ≤ 0.10 with changes in surface displacement ≤ 0.5%, energy
   ≤ 0.2%, surface stress ≤ 2% and sampled surface peak ≤ 5%. Surface
   changes use area-weighted vector and tensor norms on common stations,
   normalized by the current field. These are engineering stopping rules.
   They cannot certify a continuum maximum.
5. The other stops are a depth limit, five pilots, no new cells or a
   resource limit. Cap each candidate at 80,000 leaves and 24 million
   lookup entries. Check the actual independent dimension after support
   extension and before elasticity assembly. Reject an oversized initial
   space. If an added level exceeds a budget, retain the previous solved
   space and report the reason. Reintegrate at the requested order if
   necessary and recheck the dimension and equilibrium. Reject a final
   solve outside budget. Report order sensitivity if this last check
   invalidates a stability stop. Read `thb_adaptivity.history` and
   `thb_adaptivity.stop` in the ordinary result.

The accepted space can change with integration order near a weak support
threshold. A fixed-space check must freeze the extension. The marking
indicator omits the error of this continuation and cannot resolve features
missed by the integration or sampling rules. Dense local refinement can
still be costly for sparse direct factorization. The budget limits the
dimension, not memory, elapsed time or error.

`tests/test_physical_adapt.py` covers 50 generated straight and curved
solids plus translated, axis-permuted and scaled copies. It checks volume,
reaction, clamp trace, normalized energy and unchanged inputs. Manufactured
polynomials test both terms of the Navier operator. Mixed split patterns
test affine reproduction and C¹ matching. Separate tests change the
traction direction, exceed budgets, corrupt nesting and request invalid
depths. The [crossed-cut report](../results/adaptive-grid.md) evaluates
one known case against a whole-body FEM with 995,340 free DOFs.

The [fixed-field quadrature check](../results/thb-marking-quadrature.md)
measures how much squared residual alternative marking sets capture and
how they expand. It distinguishes sensitivity of the marking decision
from stress sensitivity at fixed extension. Its scope is five marking
states on two bodies. A [panel subdivision check](../results/thb-panel-check.md)
adds a fresh U and records both set retention and a failed local screen.
The [failed knot-split trial](../results/knot-split-quadrature.md)
is separate from the optional product integration described below.

### Direct solver and budget screening

The common physical C¹ driver uses `SCT_THB_DIRECT=auto` for uniform,
transverse and adaptive studies. On Linux an isolated process checks the
LP64 runtime with a two-row SPD solve before loading the study. It tries
`libmkl_rt.so.3` under MKLROOT, the active Python environment, the user's
local `~/.local/share/solidcraft-trivariate/mkl` directory and the
loader path. No MKL binary ships with the solver. Auto uses SciPy SuperLU
if the probe is unavailable. Request `scipy` or `mkl` explicitly to pin
the backend. An explicit MKL request must pass the probe. No fallback on
a numerical failure. The default MKL thread ceiling is four, limited by
CPU affinity. Override it with a positive `SCT_THB_THREADS`. OpenBLAS
stays at one thread. The Rust volume workers have their own schedule.

The reduced form is symmetric. PARDISO takes sorted zero-based LP64 upper
CSR with positive diagonal. Refuse nonfinite data, perturbed pivots and
factorization errors. Evaluate projected residual and force balance with
the original stiffness. The portable solver retains its symmetric
ordering, matching permutations and positive-pivot checks.

One adaptive study owns one factorization. On a new grid release it
before assembly. On the very same hierarchy and identical canonical
extension (including clamp) and graph, reuse symbolic analysis. Only an
identical operator can reuse numerical factors directly. Recompute the
volume moments at the requested order. Retain one boundary load only on
the same hierarchy at the same face order. Caches expire on return or
error. There is no matrix or factor file.

* `SCT_THB_REUSE=off` forces fresh factorizations. The default is
  `symbolic`. The experimental MKL option `pcg` solves the actual new
  matrix by preconditioned CG on a matching space, starting at the pilot
  displacement with the pilot factors as a fixed preconditioner. Use
  relative target 1e-12 and at most 20 iterations. Refuse breakdown,
  nonpositive sampled curvature, insufficient true residual or force
  imbalance. This checks only visited directions. Keep direct numerical
  factorization as the default SPD check.
* On a **new** candidate at order at least nine with native quadrature,
  the automatic schedule can first count a lower bound. Omit this screen
  for the initial and final accepted grids and for `check-order`.
  Preserve every third node on each axis, starting at the second, with
  the original factors and weights. The retained tensor product is a
  subset of the full discrete rule. Cardinal Q2 values are nonnegative
  on the local cell including the grid roundoff margin. Extraction and
  truncation have nonnegative coefficients. Each retained contribution
  therefore gives a lower sum for the unextended spline mass.
* For the retained floating-point stations and measures, guard the
  signed power-to-cardinal contraction before any sparse accumulation.
  Let N cover the number of retained points, local indices, extraction
  entries and 128 additional operations per path for powers, reduction
  and normalization. With epsilon the binary64 machine epsilon, use
  g = 128 N epsilon. For g below one the usual accumulation error
  N epsilon / (1 − N epsilon) is below 2 N epsilon. Each monomial used
  in this contraction has magnitude below two, and each column has
  absolute sum at most 2.5³. Subtract g times the local zeroth moment
  (with a tiny normal floor), then clamp the lower estimate to zero.
  Reduce these nonnegative masses by the usual extraction, divide by the
  same whole-box support and discount the ratio by a further factor
  1 − g. Disable screening for negative extraction entries, unsafe
  scales or nonfinite estimates. This bounds discrete support at those
  floating samples. It does not certify CAD volume or the quadrature
  error of the continuous problem.
* Count three free components per strong site on the free side of the
  clamp. Never count weak extensions. Only a strict excess over the cap
  rejects a proposal early, recorded as `rejected_dof_lower_bound`.
  Otherwise run full integration and the usual extension, which report
  an actual overrun as `rejected_dof_budget`. No screened integrals enter
  the stiffness, the load, the estimator or a returned result.

Validation covers 50 generated curved shapes with transformed copies,
paired full rules and threshold cases, an unavailable ABI and a forced
factorization failure, graph and constraint changes, repeated loads and
50 independent dense SPD controls when MKL is available. See the
[engineering replay](../reviews/thb-solver-options.md).

### Matrix-free corrections on physical THB grids

The adaptive driver has four experimental choices through three controls. Native
geometry, cut-support continuation, marking, the displacement space and
boundary integration retain their existing contracts. No persistent
operators, factors, geometry copies or GPU dependencies.

* `SCT_THB_REUSE=matrix-free` assembles and factors the pilot. On the same
  immutable hierarchy and compatible free coefficients it applies
  the new order as a Rust operator, with the old factors as a fixed PCG
  preconditioner. No stiffness matrix is built for that correction.
  Require identical canonical extensions or switches between empty rows
  and multi-point extrapolation rows only. All common rows and all
  singletons, including the independent coefficients, must agree. Always
  reproject with the current extension. Other changes require fresh
  assembly. A depth stop on
  a newly accepted grid can therefore have zero matrix-free passes.
  Both SciPy and LP64 PARDISO are usable. Require the Rust helper.
  The PCG checks and 20-step bound above apply. A failed correction
  refuses the solve. The default retains direct pivot checks.
* `SCT_THB_REUSE=two-level` replaces the fine factor by additive Schwarz
  and a base-grid Galerkin correction. Form the untruncated dyadic
  prolongation to retained THB coefficients. Recompute coarse support
  from the **same** moments, extend on the coarse grid, restrict to strong
  free fine coefficients and reapply the fine extension. Check the
  antisymmetric clamp pair and reproduction of the clamp-normal linear
  displacement mode. Reduced spaces need not be nested. With the resulting
  transfer T use Tᵀ A T. Reject missing columns, loss of a required mode,
  a non-coarsening transfer or a failed factorization. At a single level
  use a direct solve. Group at most eight sites per coarse unit box.
  When a group's minimum support ratio is below 1/4 include up to 16
  neighbours of its centroid. Solve local principal systems on all three
  components with reciprocal square-root overlap weights on both sides.
  The pilot still uses an assembled fine operator. The identical-space
  correction uses the Rust action. Cap each PCG solve at 160 iterations
  and retain the same residual and equilibrium requirements.
* `SCT_THB_STENCIL=rust` contracts the existing upper-block coefficient
  table in parallel for levels inside the stencil budget. Each output
  row has one writer. Refuse invalid incidence. The NumPy stencil remains
  standard. Both Rust assembly and action respect `SCT_THB_THREADS`,
  default four within the available parallelism.
* `SCT_THB_INTEGRATION=product` changes the **volume rule** for adaptive
  layouts. Require exact separation in the stored homogeneous controls
  and an exactly aligned signed physical axis. Across parameter index i
  and transverse multi-index j require positive separable weights
  wᵢⱼ = aᵢ bⱼ, axial coordinates depending only on i and remaining
  coordinates depending only on j. Test by cross multiplication. On a
  certified span the image is then a Cartesian product. The end interval
  is sufficient because the chart is one-to-one in its interior.
  Clip it against every incident leaf and integrate powers 0–4 by their
  antiderivatives in leaf coordinates. For three independent axes the
  box contribution uses no sampling. For one factor keep the original
  transverse panels with the physical area measure. Use ordinary native
  quadrature for every other chart. Each span enters exactly once.
  No interior classification from a bounding box or a positive sample.
  The budget screen retains box terms and a positive subset of the
  transverse and general terms. Report actual quadrature stations.
  This option can change support, marking and the discrete solution.

See the [operator and checks](../reviews/thb-action.md). Run
`tests/test_physical_action.py` with the release helper using the
physical suite below. Require 50 generated geometries and transformed
copies, pointwise virtual-work error below 2e-11 relative to the trial
self-work, relative stiffness difference below 1e-12 and the existing
equilibrium and field regression checks for unchanged integration.
Test the new volume rule separately with analytic volumes and monomials.
A different quadrature is not an equivalence or accuracy claim.

### Native THB volume moments

Keep the same certified domains, panel edges, Gauss factors, determinant
test, leaf lookup, 125 monomials per leaf, boundary rule and equilibrium
gates. The accelerated reduction applies to the two physical THB layouts
above on degree 1–4 tensor charts. It changes no CAD, field, tolerance,
job or result format. Nonfinite coordinates, invalid denominators,
nonpositive interior determinants and out-of-grid samples remain errors.
The NumPy path is the numerical control. Reduction order can change
floating-point roundoff, especially at support or marking thresholds.

Rebuild `physical-grid-cells` with the checkout before running the common
driver. It shares the existing univariate basis tables and uses Rust to
evaluate volume quadrature on uniform and THB requests. Both retain
their own panel rules. Set
`SCT_THB_MOMENTS=numpy` for the previous volume implementation. Other
values are refused. The library-level Python calls without a kernel use
NumPy. Both paths retain the independent linear solver choice and the
same boundary integration. No fallback on a failed native rule.

The Rust helper accepts only transient numeric buffers for this step.
It groups charts by sample count and reduces up to four groups in a
fixed order. The adaptive driver can retain up to 128 MiB of pilot
geometry within the solve. It reassigns those samples to the new leaves
for every pass. It never caches stiffness moments across levels.
The symmetric stencil uses the 63 nonnegative tensor displacement
offsets in lexicographic order and mirrors the off-diagonal blocks.
Levels above 80,000 indexed nodes use the original sparse scatter.

See [implementation checks and stage timings](../reviews/thb-moments.md).
Build the helper as above and run
`PYTHONPATH=scripts:scripts/experiments python3 -m unittest discover -s tests -p 'test_physical*.py'`.
Engineering acceptance uses 50 seeded instances with rigid motions and
scaling, analytic moments and direct NumPy checks, and invalid inputs.
For the archived crossed cut replay the uncached automatic driver at the
same orders, direct solver, depth and DOF cap. Require the same marked
cells, stopping reason, final DOF and sample counts, residual and force
balance below 1e-8, relative energy difference below 1e-9, maximum
coefficient difference below 1e-9 mm and the same two 0.5 mm peak
stations as the archived automatic solution. Record elapsed time and
stage costs locally. This is a regression check on one workstation,
not a performance study.


### Terminal solves and swept-wall prediction

`--thb-schedule` requires `--adaptive-thb`. The three choices are
`adaptive` (default), `check-order` (retain the original pilot schedule)
and `predict` (opt-in transverse prediction). The reported schedule
is the request. The flag `thb_adaptivity.predicted` records use of
the predictor. Unknown schedules are refused.

At depth four or greater, prediction uses the same concave swept-wall
detector and curvature bands as transverse THB. Require a complete
sequence through the requested depth, including space for its geometric
leaves and lookup. Start at the penultimate depth and take the union
of the retained transverse bands, mechanically marked neighbourhoods
and clamp pairs. Split only transverse axes. If unavailable or above
budget on the initial grid, use the standard adaptive seed. A later
resource stop follows the ordinary last-accepted-grid rule.

A `terminal_order` row uses the final integration order immediately.
A `requested_order` row recomputes an accepted grid. Compare quadrature
orders separately from differences between hierarchies. See the
[measured replay and limits](../reviews/thb-schedule.md).

Engineering acceptance on top of `0fc91d1d`. The standard adaptive
schedule can use the requested integration order directly on a grid
known to be terminal by depth or pass count. Keep the previous two-order
diagnostic available. Earlier stops and budget rejection must still
deliver an equilibrated field at the requested order or explicitly
refuse. Do not claim order stability from two different grids. No change
to the CAD, field, quadrature rules, load, solver or budget.

On the archived crossed cut use the previous inputs, depth five, 90,000
free component budget, order 16 and LP64 MKL. For the standard schedule
require the previous final masks, DOFs, sample count and peak stations,
energy and coefficient gates from the native moments replay and one fewer
solve. Check generated geometries and transformations, early stops,
invalid schedules, budgets and an initial grid already at the limit.

Separately test a swept-wall predictor. Where the curvature bands extend
to the requested depth, start one level short, mark by the same mechanical
indicator and retain the transverse curvature bands. Test whether a pilot
and a final solve suffice. Use the existing [profile and equilibrium
criteria](../results/physical-thb-protocol.md) against the independent
995,340-free-DOF FEM only after solving. Check order 10 with fixed
extension against order 16. Record any failed checks, stage times and
limits. This predictor changes the grid and must remain opt-in. No
claim of general peak accuracy, convergence or speed.
