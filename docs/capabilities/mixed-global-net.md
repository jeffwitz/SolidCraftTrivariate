# A global cubic net across a terminating material layer

Opt in with `Plan::global(budget)` on an unmodified
[direct plan](direct-uspline.md). The result owns the geometry, sparse
scalar extraction and source incidence of a working partition. The two
sketch sweeps, fitted rails, tolerance envelope, material and persistent
history stay unchanged. No surface reconstruction participates.
[Background and alternatives](../plans/2026-12-17-global-uspline-continuity.md).

## Scope

Use the [compatible net](mixed-compatible-lines.md) as incumbent. On
the same depth-adjusted closure look for a height sheet containing both
boxes and a triangular tip. A sheet uses the transitive closure of
joins tangent to height. All box rulings of a contributing sheet must
have positive constant weight along height, equal affine steps and
positive width along the sweep frame's height axis. At each sweep
Bernstein index require a unique width across the four depth ordinates
and across incident contributors. Use the original sweep interval and its cubic index,
including the shared endpoint of consecutive intervals. The opposite
wall of an opening can use the same speed function without sharing
any of its controls. No spatial matching is involved.
With no prescription or conflicting widths return the incumbent.

## Prescribe a speed function

Leave the taper and both triangular tips fixed. Let W be the maximum
prescribed width. On each eligible all-box neighbour of minimum width L,
replace the constant step L/3 by Lw/(3W) at stations with width w. Else
keep L/3. The ordinates define a polynomial prescription, without division
by the value of a small fibre at run time. The ratio to the taper's step
w/3 is L/W at every prescribed index. The test on the full homogeneous
nets remains necessary. The other end of a rational collar keeps its
original gauge and tangent. On unweighted sheets one can put two equal
steps at the busier end. At a tie reserve one step for each end.

A difference of two wall heights can have a break in its derivatives
at a station where one wall alone is smooth. Test the paced homogeneous
rows against the incumbent sweep ratios through the original order.
If one identity fails, mark just the run connected by smooth sweep
joins in this height sheet. Reconstruct the run's positive knot widths
from each left fraction t by multiplying the previous width by
(1−t)/t. Linearly interpolate the two outside speeds over that knot
coordinate. Use the same values through depth. This gives an exactly
affine speed profile on the run with positive Bernstein ordinates no
larger than one, with unchanged endpoints and zero second derivative.
The height ratios can then fail locally. Leave those joins at C⁰ if so.
The other wall and all disconnected runs remain eligible. An
inconsistent knot metric keeps the incumbent.
The final check on extraction columns also guards against a change
of support, even where the speed is admissible.

For fixed tangential parameters each displacement is along height and
bounded by one third of the local thickness, by positive Bernstein
averaging with the same weights on each end. In the collar the common
weight multiplier is constant across the sheet and the physical setback
at the upper end is even smaller. Control ordinates stay strictly ordered.
The rational segment is strictly increasing with positive endpoint
derivatives and covers the previous segment once. This is a triangular
change of chart with positive determinant. The previous orientation,
material coverage and declared boundary degeneracies are preserved.
No promise is made about arbitrary subsequent control displacements.

## What happens at a missing quadrant?

Extending a height string across one side of a depth face changes the
transverse coefficients used for depth extraction. The opposite side
can end at the void. For a free end, use the unique order and interval
ratio offered on that side by depth-connected neighbours. Exclude every
control incident to an actual height join. When an opening interrupts
the depth string, use the already smooth sweep joins between free ends
on the same side to carry missing prescriptions. Local depth data have
priority. Only a singleton set of continuations can supply a restriction.
Conflicting requests keep the free end unchanged. With A,B,F in the material and k the ratio
of the omitted to material knot length, use the auxiliary ordinates

    D = F + k(F-B)
    E = 2D - F + k²(F-2B+A).

These are the unique continuation data for the first two derivatives
of a cubic. C¹ needs only D. Use the same blossom substitutions as on
an interior joint. The next equal interval of a split layer changes the
extreme polar value Q to Q' = (1+h)Q - hB, where B here is the adjacent
polar value and h is the omitted fraction of the interval pair. Its row
becomes (Q' + hB)/(1+h). This invertible triangular change reproduces
the same end data and matches the restriction of the longer string.
The auxiliary indices are local to the end and are compacted during
extraction. The number of independent columns at a free end is unchanged.
There is no new cell in the void, shared unknown across opposite walls,
or imposed derivative across an exposed boundary.

## Two layouts and explicit budgets

* Compact restricts the height pass to C¹. This separates the two end
  jets of a single cubic. Other directions can still reach C².
* Midpoint bisects each tipped sheet once if the element budget allows.
  A box gets two cubic intervals and a prism gets two triangles times
  depth. For a prism, at fixed radial parameter s, write r = s u. In row
  i the angular factor is degree i in u. Split the rows of degrees 0
  through 3 by de Casteljau at one half, reversing the ordering for a
  right tip. The new interface follows a ray from the apex. These are
  exact affine restrictions on both simplices. A simple cubic knot in
  a box gives five univariate functions, enough for separate three- and
  two-coefficient end jets. The full extraction decides which orders
  actually survive. Prism joins remain C⁰.

Try height, depth and sweep in this order on each layout. Keep a strict
improvement in at least one of fewer C⁰ or more C² joins with no loss
in the other count relative to the incumbent. Require no more controls
than the original compatible net and maximum support at most 4³ elements
for a replacement. Require each original join between distinct
pieces to retain at least its prior order, even after splitting.
This check excludes same-piece closure cuts. Compact can reduce an
internal C² knot to C¹. The [measured ledger](../results/mixed-global.md)
includes such changes on the controls.
A tie keeps the earlier choice. The bounded search does not certify
global optimality.
A result below the closure budget refuses. Broken gauges, traces,
weights, topology, extraction recovery or dimension checks give explicit
errors. All operations on the fitted input use exact rational arithmetic.

`element_sources` and `face_sources` refer to the original closure, with
None for internal cuts. The height window on a prism denotes its fraction
of the fan in increasing physical height. `original_orders` takes the
minimum across every fragment. `counts()` excludes same-parent closure
cuts. This is a parametric continuity guarantee on the scalar columns,
not a fitted mechanical analysis or a proof of all U-spline layout axioms.

## Verification

Run the [frozen protocol](../results/mixed-global-protocol.md). The test
suite checks oriented incidence, half-interval identities by an independent
binomial expansion, rails, interior point correspondence, positivity,
unity, active counts, connected supports and all scalar derivative columns.
Include two orientations of circular cuts, both original histories,
50 transformed development pairs and ten reserved pairs. In addition,
exercise an actual change on 50 seeded circular bridges with and without
a round. These capability checks are outside the comparative claim. Negative cases
cover altered weights, bad incidences and a budget below the input size.
The example accepts the same native history as the compatible mode.

    cargo run --release --locked --example post_uspline -- "$model" --global
    cargo test --release --locked --test mixed_sweep -- post::lines::global:: --include-ignored --nocapture
