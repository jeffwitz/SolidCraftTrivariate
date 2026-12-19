# Claim freeze: is a labelled voxel skeleton a useful locator for old mesh defects?

Base `ca92592f`, [frozen inventory](curved-hex-inventory.md) at κ₂ 50, same
native companions and hashes. Use `feature` first; reserve the related `before`
revision for replay after committing code. Not a blind design generalization.
No shape change, no solve. This is a cheap **localization screen** before M1
or M3, not evidence that a different layout would or would not work.

## Build without the defect labels

* Sample all external native rational span faces including cap interiors on
  tensor grids with nominal step ≤ h/3 from pilot speeds. Round to closest
  grid centres, keep closest sample per occupied site with native boundary
  region and coalesced (feature, lineage). Use enclosed interior via exterior
  6-flood; this approximation is only for these closed through/connected
  void examples. No claim of an exact atlas membership or distance to CAD.
  Grid anchored at native control minima, pitches 0.4 and 0.2 mm, phase
  (.31,.43,.57) plus repeat 0.2 at (.81,.93,.07). Use SciPy exact Euclidean
  nearest-site indices, no per-face fields. Keep one winner per grid point.
* Sheet candidates are midpoints of interior 6-neighbour edges with different
  winning lineages, each endpoint at least 2h from its winning voxel. Require
  rays to winning sites from midpoint at ≥60°, longer ≤1.35 times shorter.
  Include adjacent faces (wedge bisectors); angle suppresses smooth switches.
  Same-lineage self competition is missed. These are voxel proxies, not all
  constrained local minima or a certified medial complex.
* Seam proxy: three distinct competing lineages within 2h of a sheet sample
  with pairwise angle and distance tests as above from that sample. Termination
  proxy: within the same pair in a ball of radius 3h the magnitude of the
  mean unit direction to other midpoints projected into the bisector tangent
  plane exceeds 0.45 (at least six neighbours). This measures one-sidedness,
  not exact topology. Use the union. Also report full sheets, not for gating.
* Gates on each grid: enclosed volume (inside + half shell) within 2% of the
  independent native integrated value; verify 128 deterministic random inside
  distances against a KD-tree of occupied sites (absolute 1e-8 mm); test a
  manufactured cube, plate and artificial smooth label seam. Empty detectors,
  failed checks or missing observations are indeterminate, never a pass.

## Comparison and stopping rule

Use minimum Euclidean distance from a 3×3×3 grid of parametric endpoints and
midpoints of each original cell or 3×3 on each linked face (first side).
Count a hit at ≤2 mm, with 1 and 3 mm diagnostics. No target-dependent shifts,
length scale or voxel masking. Compare nonregular cells and independently
angle-obstructed cells to regular keep/split cells. Compare conflicting pairs
only against matching pairs with two plans. Report raw control hit rate and a
size/depth control: mean rate over ten nearest controls per target (reuse
allowed), Euclidean distance in log(bounding-box diagonal of sampled object),
log(wall distance of parametric centre + 0.2 mm) from occupied sites. This
is descriptive, not an independence or significance test.

Proceed to a more expensive medial pilot **only if** for conflicts and at
least one cell class, on **both fine phases and both revisions**, at least
50% of targets are hit, at least 15 percentage points above matched controls
and ≥1.5 times their rate. Require those same classes on both revisions.
Coarse results are sensitivity only. Otherwise stop this route as a defect
locator; revert to H0. Do not tune and rescore. A negative result is not a
rejection of concentric layers or a direct test of repartitioning.

## Later M3 decision, not measured here

Freeze builders, common physical size/metric, closure and budgets on a new
corpus before any comparison. Compare two actual whole layouts, not an open
proposal vs a final mesh. Keep protected regions and geometric gates identical.
Primary metrics: count and fraction of nonregular cells; fraction of cells
proved κ₂≤50 (report material volume fraction too); internal extraordinary
edges (valence ≠4); total element count; count and rate of incompatible
proposed tangential subdivisions **before** closure, zero after closure.
Require at least 30% fewer nonregular cells and conflicts (both counts and
rates; zero stays zero), no loss of proved coverage, at most 25% extra
cells or extraordinary edges and no unresolved traces or singular cells at
strict delivery. A layout failing delivery cannot win. For a cube prefer a
single valid block over obligatory layers. Investigate layers only where
sheet tangential extent exceeds three times local opposing-wall thickness;
otherwise prefer core. This heuristic does not enter the localization test.
