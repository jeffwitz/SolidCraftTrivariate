# Material connectivity of immersed splines

Experimental capability on the [mixed sweep](mixed-physical.md). Use the
original certified private section stream, a single material and the
Cartesian Q2 hierarchy of that driver. Add `--audit-supports` to print
counts before assembly and include them in the result. SymPy is needed
only for the audit. The diagnostic keeps the existing solution and warns
if it shares coefficients across disconnected material.

## When can one function span a void?

Intersect the **open positive set of each truncated column** with the
interior of the material. Connect fragments across positive-area windows
only. A path through another leaf outside this set cannot connect them.
For example a quadratic spline spanning both arms of a fork belongs to
one component if it reaches the bridge with positive thickness and to
two if its support starts at the top face of the bridge. Looking only at
the number of fragments inside a single leaf misses this second case.
This is the support-based idea in [Wunsch et al.](https://doi.org/10.1007/s00366-025-02163-7).

1. Work with rational coordinates in the certified sweep frame, before
   any [divider cancellation](mixed-section-dividers.md). Require a
   continuous sequence of slabs in the projection, increasing cubic
   abscissa and ordered cubic transverse graphs by whole control rows.
   Half-open bookkeeping may assign endpoints to bins but positive
   material always requires nonempty interior.
2. Isolate the union of real grid-crossing roots of all graphs in a
   slab, including coincident roots. One rational witness per complementary
   open interval determines the entire order there. Clip transverse
   rectangles to the finest bins. Connect common sides of positive
   length over the interval. Clip both traces at every slab station and
   require two strictly positive overlap lengths. Across an interior
   simple root, a clipped interval positive on both sides cannot have
   zero width at the root. Reject unresolved or multiple interior
   contacts. A certified nested round confined to the last z bin
   retracts vertically onto its attached base in that bin. Reject a
   different band, gaps in the sweep and more than 500,000 graph nodes.
3. Collapse these connections inside each actual leaf. Its nonnegative
   cardinal Q2 terms are positive throughout its interior. On a low or
   high face exactly the first or last two indices in that direction
   have a positive trace. Check both truncated column sets across each
   attached window. Reject signed extraction or inconsistent traces.
   Retain only the positive columns for each graph edge.
4. `mixed_connectivity.duplicate` assigns a column to each connected
   component. Its local extraction uses the original coefficients
   on that component, zero elsewhere. Folding these columns by origin
   must recover every original row exactly. Empty supports drop out.
   The procedure neither changes the native body nor creates a persisted
   spline mesh. Topological decisions have no closing tolerance.

This is conditional on the Rust sweep certificate. The diagnostic does not
validate an arbitrary set of input surfaces. It establishes no conditioning,
convergence or stress error result. The [frozen controls](../results/mixed-support-connectivity.md)
include a thin bridge, a true slot within one leaf and a point contact.
