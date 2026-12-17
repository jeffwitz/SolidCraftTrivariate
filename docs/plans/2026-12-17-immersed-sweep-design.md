# Local U-spline construction for immersed analysis

**Capability proposal, based on f45ac428.** No new admission, storage format,
solver default or benchmark result. The immediate target is an editable pair
of overlapping sweeps with a common projection. A general trimmed volume
and arbitrary nonseparable surfaces are outside this first construction.

## Implementation record

The three experiments are now available independently. Read the
[section comparison](../results/mixed-section-dividers.md), [support
audit](../results/mixed-support-connectivity.md), [separated
solution](../results/mixed-separated-field.md) and [local degree
results](../results/mixed-local-strips.md). The last construction ends
at degree changes and prism interfaces. A single global U-spline with
those transitions has not been demonstrated.

## What should depend on what?

    Sketch rails, sweeps and edge treatments
        |
        +-- shared material intervals, incidence, orientation and design lineage
              |
              +-- native volumes and local geometric spline controls
              |      +-- optional standalone U-spline extraction
              |
              +-- temporary sections clipped to physical THB leaves
                     +-- material connectivity, moments and boundary loads
                            +-- immersed displacement solve

Use one operation graph. A local geometric edit invalidates affected intervals
and their dependent neighbours. Neither the physical analysis grid nor an
extracted closure may determine the next CAD partition. Keep persistent NURBS
parents and edge semantics under the [current contract](../decisions/2026-12-01-native-nurbs-body-format.md).
Any alternative persisted representation needs its own owner decision.
Never route a failed operation through a surface Boolean.

On the rounded [two-cut example](../results/mixed-physical.md), 449 pieces
with 24 partial joins suffice for the immersed study. Closing the mesh
requires 523 elements. At fixed local grid the three routes agree in the
aggregate stress comparison at 521 probes. The [compatible cubic net](../results/mixed-compatible-lines.md)
has 228 C⁰ faces among 982 joins between distinct input pieces. The
parametric geometric order does not determine the physical stress order.
Neither experiment gives a general speedup or a converged peak.

## Construct the geometry from the operations

1. **Choose a common projection in the sketch frames.** Separate actual
   topology events (turn, contact, wall crossing, start or end of material)
   from subdivisions needed only for a curve enclosure. Reuse
   [straight rails and bounded curved fits](../capabilities/direct-uspline.md).
   Order the graphs over each whole interval. Require positive weights,
   positive interior orientation, certified coverage and no double coverage.
   Record any boundary degeneracy independently. Refuse an unresolved event.
2. **Build the smallest useful local pieces.** For a material rectangle
   bounded by four graphs use

       F(s,t,w) = (X(s), L(s) + t (H(s) − L(s)), A(s) + w (B(s) − A(s))).

   In these oriented coordinates the determinant is X′(H−L)(B−A).
   Cubic polynomial graphs need at most degree (3,1,1) on an ordinary
   piece. Retain the natural degree of a straight region. Preserve the
   [triangular prism](../capabilities/mixed-sweep.md) at a certified
   taper and the rational chart of a round. A zero width is admissible
   only under a specific boundary certificate. Join a smaller region
   to its exact subface. Terminate the split there.
3. **Construct spline functions on compatible regions.** In each tensor
   strip start with the curve knots. For degree three, simple, double
   and triple interior knots guarantee C², C¹ and C⁰ respectively.
   Remove a knot exactly when inverse insertion reproduces every
   homogeneous row and retains the design contract. Match face windows,
   orientation and gauge. Require consistent positive interval ratios
   around cycles before imposing derivative constraints. First try
   C² along regular rails, then C¹, then C⁰. Preserve required design
   creases, radii and tangencies independently of this choice.
4. **Keep the U-spline claim precise.** On a compatible Bézier mesh use
   the existing [compatible line extraction](../capabilities/mixed-compatible-lines.md).
   For the proposed variable degrees, match traces in a common elevated
   space and check the local basis again. Require nonnegativity, unity,
   correct dimension, local independence, bounded support and exact
   homogeneous reconstruction. A T junction can use an oriented restriction
   of a master trace only if all neighbouring constraints are consistent.
   Otherwise stop the spline region there and retain exact material
   incidence. A collection of local spline regions is not automatically
   a single admissible U-spline. Keep full closure as an optional derived
   view when a standalone net is required.

Among certified alternatives preserve design identities and unchanged
regions first. Minimize propagation, then changed parents and stored
coefficients. Prefer higher continuity for equal locality and cost.
Never trade a geometric proof or an authored sharp edge for a face count.

## First integration experiment · remove artificial cuts before clipping

The [current section rule](../capabilities/mixed-physical.md) already
integrates proven full leaves analytically. It still visits neighbouring
material rectangles separately. Consider two rectangles with identical
z bounds, sharing a moving artificial divider m(s) between a(s) and b(s).
For a leaf with local coordinate u, let P(y) be the clipped primitive of
u to the desired power, including physical scaling. Then

    [P(m) − P(a)] + [P(b) − P(m)] = P(b) − P(a).

Eliminate m **before** finding its crossings with grid planes. Even a
curved internal divider then contributes no integration events. A first
implementation should match normalized exact graphs over the same sweep
interval and merge only full shared sides with identical other bounds.
For partial joins, split the comparison window temporarily and cancel
only proven common subintervals. Retain a disjoint positive cover and
keep the input interfaces available to the topology and load routines.

For example, partition the unit cube at y = 1/4 + x/2. Consider a
leaf with x and z in [0,1] and y in [1/3,2/3]. The interface crosses
its two y limits at x = 1/6 and 5/6. Neither side alone contains the
leaf. Their union is the cube, so both crossings disappear and the
leaf is full. For powers i,j,k in its own unit coordinates the integral
is 1 / [3(i+1)(j+1)(k+1)]. Replacing the shared divider by two distinct
walls with a gap invalidates the cancellation, however small the gap.

Apply the union test for complete leaves to these larger rectangles.
A full leaf contained in their union may have failed the separate tests.
Use numerical section quadrature for inconclusive coverage. Keep the
angular rule on circular bands and integrate loaded surface regions
separately. Never cancel across different materials, disconnected pieces,
physical gaps or distinct load regions in a boundary integral. Cache by
local geometry, physical frame, leaf box and moment convention. A changed
grid frame invalidates its dependent entries. Keep the solve independent
of display sampling.

## Protect a thin slot from artificial stiffness

For each **actual truncated** background basis function N, intersect the
open set where N is positive with the material. Build connected components
from fragments inside this set using certified positive-area joins. Do not
connect across point contacts or through a path outside the support. A
parent identifier or a filled-cell fraction alone is insufficient. The
[existing sweep groups](../capabilities/mixed-sweep.md) do this for a
different basis. Their graph needs clipping for THB.

First report split supports. Then test one independent coefficient per
component, using N restricted to that component and zero elsewhere.
Keep per-fragment moments where two components occupy one leaf. Apply the
same component labels to small-support extension, constraints, reactions,
evaluation and residuals. Test rank, affine reproduction and physical
gradient traces after truncation and extension. A connected thin ligament
must remain connected. Subdivide unresolved fragments locally or return
an indeterminate result. These are new analysis checks, not CAD gates.

## Decision sequence

1. On a box, introduce a moving artificial divider and a partial join.
   Compare all 125 moments to the analytic box, with and without cancellation.
   Add a narrow real slot and a material mismatch that must not cancel.
   On the two-cut control keep the physical grid, THB masks and job fixed.
   Track surviving events, full leaves, time including preprocessing,
   memory, load and support selection, energy and tensor probes.
2. Test the split-support detector on a fork loaded on one arm, a fork
   with a thin bridge inside the support and a connected uncut bar.
   Compare to an independent reference at stated degrees of freedom.
   Enrichment changes the trial space. Keep this study separate from
   integration invariance.
3. Try mixed-degree geometric extraction on regular strips, then prism
   transitions. Measure rebuilt neighbourhoods after an edit and
   controls saved relative to the cubic net. One failed extraction must
   leave the certified material usable. Freeze any quantitative claim
   and held-out examples before measuring gains.

## Related methods

[Thomas et al.](https://doi.org/10.1016/j.cma.2022.115515) give the
admissibility and basis construction for U-splines. The proposed prism
and partial-interface combinations require independent verification.
[Antolin, Buffa and Martinelli](https://arxiv.org/abs/1903.03362)
separate integration reparameterizations from approximation on V-reps.
[Divi et al.](https://doi.org/10.1093/jom/ufac015) study residual adaptivity
with immersed THB splines. [Wunsch et al.](https://doi.org/10.1007/s00366-025-02163-7)
build material topology alongside quadrature and enrich by connectivity
inside each basis support. The exact rail cancellation proposed above
uses this project's particular swept geometry.
