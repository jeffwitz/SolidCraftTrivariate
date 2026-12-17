# Independent physical spline coefficients across voids

Experimental capability on the [mixed sweep](mixed-physical.md). Requires
the original sweep certificate and the [support connectivity
audit](mixed-support-connectivity.md). Single material, uniform or central
THB band and the full horizontal base clamp with constant end traction
of that experiment. No host dependency. No new persistent representation.

## Construction

A restricted column is the original truncated spline on one positive
component and zero on the others. These columns sum to the original
function. A path through empty space cannot transmit a displacement
constraint. A path in the material inside the support still ties its two
ends. Within the material an interior zero of a nonnegative C¹ spline
has zero gradient. Separating at such zeros preserves the first-order
matching. This argument makes no assertion across an exterior void.

1. Extract the true components before integration regrouping. For each
   leaf fragment retain the identities of the contributing sweep regions.
   If a leaf has several fragments, recompute its 125 physical moments
   and its 27 load entries separately by source region. Require the sums
   to recover the original leaf to 1e-10 of the whole leaf volume and
   face area. Reject an angular band intersecting a multiple-fragment
   leaf or a source region visiting two fragments of one leaf.
2. Normalize each component integral against the full uncut support
   integral of the original column. This avoids inflating the fraction
   by counting only occupied cells in the denominator. The 0.001 support
   threshold is unchanged. For weak components, choose only resolved
   columns sharing an actual material fragment. Minimize the weighted
   coefficient norm using inverse fourth-power distance weights subject
   to constant and affine precision at the Greville points. Check these
   four equations to 1e-10 in coarse grid units.
3. Pair the opposite clamp coefficients on each grounded fragment. Require
   a consistent partner and a path to a grounded trace for each island.
   Reject missing donors, singular location choices, unresolved support
   mass or a failed reproduction check. These tests are separate from
   the Jacobian and coverage certificates of the native model.
4. Reuse the physical Q2 elasticity assembly, solver, reaction and
   equilibrium checks. Require positive finite energy and relative
   residual and balance below 1e-8. These checks do not imply convergence.

## Reproduce

Use the [mixed physical driver](mixed-physical.md#run) with SymPy and
add `--separate-supports`. This replaces `--audit-supports` and works
with or without `--cancel-dividers`. The output is a **summary only**.
A single Cartesian coefficient per grid index cannot encode this field.
For displacements and full stress tensors in memory use
`mixed_separated.prepare`, `solve_components`, then `sample` with
interior parameters and the original source index. A nonnegative index
selects a section and −1, −2, … select angular bands. A section uses
sweep, depth and height fractions in the oriented grid frame. A band
uses angle fraction followed by the two in-plane fractions. Ambiguous
or exterior probes refuse. No default, VTU or desktop support change.

The [patch and sweep checks](../results/mixed-separated-field.md) cover
50 development and ten separately seeded scaled, translated and rotated
bar pairs. The selective pressure there is a test load, outside the
driver's uniform traction option.
