# Immersed Q2 on native mixed sections

**Experimental capability.** Given the typed sketch and edit history accepted
by the [direct mixed sweep](direct-uspline.md), recover physical integration
intervals. The default **of this example only** is the partial plan. It
does not call rectangular closure, spline extraction, a face matcher or
the host. A T junction requires no extra displacement relation here.
By default every interior material point uses the same Cartesian field.
Use the separate [physical field contract](physical-grid.md) for standard
jobs. This experiment neither changes desktop defaults nor admits arbitrary
NURBS volumes.

## Optional experimental routes

* [Curvature-first transverse THB](mixed-curvature-thb.md) builds a fresh hierarchy from exposed mixed walls with an optional traction pilot. The sparse moment path has its own budget. The uniform and central-band limits below describe the earlier modes.

* [Local polynomial strips](mixed-local-strips.md) restore the original
  cells without conforming closure. Select `--route strips`.
* [Divider cancellation](mixed-section-dividers.md) regroups the integration
  intervals with `--cancel-dividers`.
* [Connectivity](mixed-support-connectivity.md) reports shared supports
  with `--audit-supports`. Alternatively [separate the coefficients](mixed-separated-field.md)
  with `--separate-supports`. This changes the trial space and produces
  a summary only. Both options inspect the original sections.

## Conditions and evidence

* Use the positive extrusion height as third grid axis. Read the other
  axes from the right-handed cutting frame in the order sweep, negative
  depth. Apply the full start clamp and one constant traction on the
  remaining **flat end** only. The perimeter blend carries no applied load.
  Require the homogeneous linear elastic job with no pre-existing
  refinement steps. Orders 1–23 are accepted as input. The experiment
  explicitly sets both section and load rules to order 23.
* Recompute the operation graph. A historical cached result is never used
  as an integration atlas. Coverage, positive weights, non-overlap,
  monotone projection, declared contacts and the deviation bound of the
  original construction are prerequisites. The geometry is exact on its
  fitted rails. It can differ from the ideal sketch. A fitted gradient
  or a continuous geometric control net is unnecessary for this field.
* For **partial**, consume the original boxes and true triangular prisms.
  For **direct** and **compatible**, independently recover the local
  Bernstein coefficients from each extracted spline. Require the projected
  sweep coordinate to be common across each row and strictly increasing.
  Verify transverse separability and ordering of every ordinate, including
  all inner handles, and the height-only denominator. On a prism read both
  triangular rails in increasing physical order. The zero-width end is
  included by continuity. Positive weights and ordering give the full
  interval between each pair of rails. A changed speed drops out here.
* On the native mitered band, group work windows by their source cell.
  Use the original round certificate and check the setback of each
  moving side against the band height. Both extracted routes share
  this certificate. The experiment does not infer a circular blend
  from corners of an arbitrary cubic or an edited net.
* In each original sweep slab an inner transverse rectangle is obtained
  by taking the maximum lower and minimum upper Bernstein ordinates.
  In rational grid coordinates mark only complete bins contained in such
  a rectangle. Intersect the masks across every slab with positive
  overlap in that bin. Ignoring caps in this proof only misses opportunities.
  A proven full leaf receives the 125 analytic Cartesian powers exactly
  once. Exclude it from further volume contributions. Integrate the
  applied load separately, even above a full leaf.
* For other leaves isolate the grid crossings of all five cubic graphs
  on monotone branches. Evaluate the two clipped transverse primitives,
  then the univariate Gaussian rule. Use angular intervals for the
  shrinking perimeter rectangles. The sweep degree bound is 44. Grid
  roots, angular integration and the final assembly use binary64. These
  are numerical integrals, not interval enclosures. Reject a bad volume,
  nonfinite moment or impossible fill fraction. Never renormalize.
* For each transverse cubic with four equal exact ordinates, use the
  single converted grid coordinate at every station. In particular a
  constant integer stays on its knot plane in both volume and load
  clipping. A floating sum of Bernstein basis values could otherwise put
  positive mass in a certified void. Compare *all four* original ordinates.
  Equal ends alone can bound a curved opening. This rule introduces no
  small-volume cutoff or change to the graph, controls, map certificate
  or regularity class. General varying rails still use numerical evaluation.
  Keep refusing unresolved occupancy mismatches. The regression uses
  60 seeded translated and scaled box pairs with the gap on either
  transverse axis, plus a curved counterexample and thin positive strips.
* Feed active rows only to the existing physical THB support extension,
  assembly, solve and equilibrium checks. Uniform uses a single level.
  The optional local study bisects the central half of the sweep in all
  three directions once. The band is fixed to isolate integration.
  Equilibrium marking and stress accuracy require separate studies.
  Limit the finest dense working grid to 250,000 cells. Extracted controls
  also have a 4096 working-element budget. A failure stops this example.

## Run

From the repository root with Rust, NumPy and SciPy installed, use a new
output file. With a custom Cargo target directory adjust the binary path.

    export PYTHONPATH=scripts:scripts/experiments OPENBLAS_NUM_THREADS=1
    cargo build --release --locked --example mixed_moments
    mkdir -p build/mixed
    unzip -p docs/results/crossed-localization/inputs.zip feature.json > build/mixed/feature.json
    unzip -p docs/results/crossed-localization/inputs.zip job.json > build/mixed/job.json
    python3 scripts/experiments/mixed_physical.py build/mixed/feature.json build/mixed/job.json --kernel target/release/examples/mixed_moments --local --output build/mixed/local.json

The saved field includes the physical frame, coefficients, THB masks and
free count. Evaluate it with physical_thb.evaluator. Change the study with
`--count` or `--route partial|strips|direct|compatible`. The latter two paths
exist for [verification](../results/mixed-physical.md). Changing the
sampling of the visible surface cannot refine this field. Do not equate
it with a solve on the fitted trial basis or an already converged peak.

The [straight rail control](../results/mixed-affine-rails.md) separates
the earlier handle rounding discrepancy from quadrature. Its two sections
also show which cells obtain analytic moments.

Use [--cancel-dividers](mixed-section-dividers.md) to reduce the temporary
integration partition on this example. The comparison without this flag
keeps the original rectangles and physical grid.
