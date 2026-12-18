# More continuous cubic joins on the two-cut solid

The [protocol](mixed-global-protocol.md) was frozen at 162ba7c8.
The [implementation](../capabilities/mixed-global-net.md) tested here
is 9f8a5fdb. Compare against the [compatible extraction](mixed-compatible-lines.md)
on the same fitted material. The two sketches and sweep distances define
the plan. The optional round is applied at construction. The new basis
owns all of its geometry. There is no boundary reconstruction or call
to a host Boolean. The mechanical basis has not changed.

## What changed on the rounded history?

Count each original join between different input pieces once. On a
subdivided join use the lowest order on all fragments. A reported order
must hold on **every scalar extraction column**, including the rational
weight representation. These are parametric orders in compatible local
coordinates. They are counts of joins, not fractions of surface area or
physical derivatives of a displacement solution.

| Direction | Compatible C⁰ / C¹ / C² | Global C⁰ / C¹ / C² |
|---|---:|---:|
| Sweep | 166 / 29 / 315 | 166 / 29 / 315 |
| Height | 62 / 164 / 0 | 4 / 193 / 29 |
| Depth | 0 / 82 / 164 | 0 / 82 / 164 |
| **982 original joins** | **228 / 275 / 479** | **170 / 304 / 508** |

The 58 improvements are split equally between C⁰ to C¹ and C⁰ to C².
No original join between distinct pieces loses an order. This does not
undo losses in the earlier transition from the direct to the compatible
layout. The material still has 449 source pieces and 24 partial joins.
The conforming copy starts with 523 elements. One simple knot in each
of 29 boxes and a radial split in two tip prisms give 554 elements.
The 31 new internal joins consist of 29 C² box joins and two C⁰ prism
joins. The split also produces 30 extra fragments of existing joins.
Counting **all** working faces gives 215 / 344 / 560 instead of
265 / 314 / 479. That count includes same-piece closure cuts and uses
a different denominator.

![The 62 joints on the two sides of the terminating layer](../rtd/_static/global-bridge.svg)

The plate isolates the middle layer. In the local sweep frame the
plane at depth −19 mm cuts the material behind the opening. The solid
curves are the four ordered sweep coefficients of each adjoining box
on its common height face. They have unit weights and do not move in
the other two coordinates as depth varies over this layer. The dotted
curve is their midpoint. The short orange curves belong to prism
ends. A vertical station line carries no continuity classification
in this drawing.

## Other geometries and cost

| History | Choice | Compatible → global C⁰ / C¹ / C² | Controls | Support median / max | Elapsed |
|---|---|---:|---:|---:|---:|
| Two intersecting cuts with round | Midpoint | 228 / 275 / 479 → 170 / 304 / 508 | 6,535 → 6,231 | 4 / 16 | 66.18 s |
| The same cuts before rounding | Compact | 174 / 5 / 235 → 116 / 63 / 235 | 5,116 → 4,971 | 2 / 16 | 35.64 s |
| Circular pair | Compact | 82 / 0 / 81 → 58 / 24 / 81 | 2,520 → 2,368 | 2 / 12 | 5.08 s |
| Rotated circular pair | Compact | 82 / 0 / 81 → 58 / 24 / 81 | 2,520 → 2,368 | 2 / 12 | 2.52 s |

There is a tradeoff on **internal closure cuts**. The Compact layout
caps the height pass at first order. On the plain history 26 joins inside
a source piece go from C² to C¹. There are two such changes on each
circular control. These cuts are included in the change ledger. The
rounded history has no such downgrade. None of the four histories gains
a C⁰ join on an existing cut.

These single diagnostic times cover the call to Plan::global, including
the incumbent and trial layouts. They exclude sketch planning and
independent checking. Other validation tasks were active concurrently.
The primary thresholds are fewer than 228 C⁰, at least 479 C², at most
105% of 6,535 controls and support at most 64. Support counts working
elements touched by a column. Geometric controls are not mechanical
degrees of freedom. No claim is made about speed or optimality.

## Why the remaining 170 joins stop at C⁰

The four height joins involve triangular tips. For the other 166, examine
the sweep faces of the compatible net before any bisection. The diagnostic
in tests/references/global_lines.rs uses homogeneous points H = (P,w).
At an endpoint form d(A,B) = P_A w_B − P_B w_A. This gives the physical
derivative direction up to a positive factor. Test the cross product of
the two sweep derivatives at each corner using exact arithmetic.

* On 110 joins, it has a nonzero dot product with a common exposed
  edge tangent at a corner. The two incident boundary tangent planes
  there differ. A change of homogeneous gauge cannot fix a geometric
  mismatch. This witness describes the **fit**, which need not have
  the same derivatives as the ideal sketch.
* On another 44, the sweep derivatives are nonparallel at a corner
  but the preceding exterior witness was not found. These are candidates
  for a transverse shear or a different chart. We did not prove that
  either change would preserve all boundary conditions.
* On ten joins all homogeneous first differences have a common positive
  ratio over the entire face. The current compatible basis did not lift
  these joins. Tangential extraction supports and the shared interval
  metric are additional constraints. The derivative test alone cannot
  prove a valid basis.
* Two more sweep joins involve prisms. A radial split of a triangle
  does not turn its apex into a tensor-product corner.

The first corner audit used an end-to-end chord in the exposed
direction. A chord need not be tangent. The corrected audit at 3493d1f0
uses the adjacent Bernstein handle. It gives the same classification
counts. The 110, 44 and ten counts are on original joins. Counting all
fragments after bisection would give 110, 48 and ten plus four prism
fragments, which is not the original denominator.

The conclusion is specific to this fitted net. It is not a general
lower bound on C⁰ joins. A useful next test would isolate the ten
proportional cases before changing the fit of any exterior surface.

## Failed trials and limits of validation

1. A width-dependent speed alone, followed by height, depth and sweep,
   gave 238 / 298 / 446 and 6,913 controls. Doing depth first instead
   gave 394 / 109 / 479 and 7,393 controls. Both candidates failed.
   A width match changes the basis at the free end of a neighbouring
   depth string. The remedy was an algebraic continuation at that end.
2. At 008066de the midpoint layout gave 172 / 302 / 508 and 6,255
   controls. It met the aggregate numerical limits but lost two C¹
   sweep joins (working pairs 372–385 and 376–389). At a3546f83 a
   per-join veto kept the incumbent. **The primary gain gate failed**
   on that revision. The original reserved diamonds were unchanged.
3. At 3b5ec3ce carrying a missing end restriction across already
   smooth neighbours restored the two joins. Freezing a whole sheet
   when a wall had a smoother sweep derivative than the thickness
   left some curved development inputs unchanged. This failed the
   extra activation test. In the final method, interpolate the speed
   only across the affected smooth run with the actual knot ratios.
   Disconnected runs can still improve. The per-join veto remains.

### Generated inputs

| Set | Solids | Compatible C⁰ / C¹ / C² | Global C⁰ / C¹ / C² | Unchanged |
|---|---:|---:|---:|---:|
| Development diamonds | 100 | 3,100 / 1,300 / 1,200 | 3,100 / 1,300 / 1,200 | 100 |
| Original reserved diamonds | 20 | 620 / 260 / 240 | 620 / 260 / 240 | 20 |
| Supplementary diamonds | 20 | 620 / 260 / 240 | 620 / 260 / 240 | 20 |
| Supplementary circular cuts | 20 | 2,212 / 974 / 2,218 | 1,760 / 1,311 / 2,333 | 0 |

All diamond histories kept the incumbent. A layer can end in adjacent
prisms with no interior box to supply its width. The 50 additional
development histories with circular cuts (17 plain and 33 rounded)
all exercised an improvement. The test checks each input individually.
It includes translations, quarter turns, scales and different radii.
The same input parameter choices can give repeated topology.

The [supplementary schedule](mixed-global-recheck-protocol.md) was
committed at 3a4d69d6. On the preceding whole-sheet revision 3b5ec3ce
its circular controls gave 1,816 / 1,259 / 2,329 with two unchanged
solids. The local repair was developed on the activation failures
and committed before that supplemental circular run reported its result.
No parameter was chosen from the reserved results. We report the
repeated schedules as regression checks. They do not measure performance
on arbitrary new shape families.

For the ranked layouts, exact recovery and ordered rational fibres are
the material argument. Tests independently check the endpoint controls,
one interior inverse correspondence on unsplit boxes, all half-interval
coefficients by binomial expansion on boxes and both prism orientations,
incidences, positive weights, unity, local active counts, connected
supports and finite differences of each column through its declared
order. The analytical volume checks concern the original fitted domain.
There is no new claim about arbitrary cuts, ideal circle exactness,
global U-spline admissibility, stiffness or stress jumps.

## Reproduction

Use the [changed-face ledger](mixed-global-changes.txt) as a delta
against the [compatible ledger](mixed-compatible-lines.txt).
Each F row lists model (0 rounded, 1 plain, 2 and 3 circular orientations),
normal axis (0 sweep, 1 height, 2 depth), left and right input pieces,
left and right original working elements, old order and minimum new order.
Equal input pieces identify closure cuts. Exclude them from the table.
The two circular orientations use the same local indexing.

    cargo test --release --locked --offline --test mixed_sweep -- post::lines::global:: --include-ignored --skip post::lines::global::reserved --nocapture
    cargo test --release --locked --offline --test mixed_sweep -- post::lines::global::reserved --include-ignored --nocapture
    cargo test --release --locked --offline --test mixed_sweep -- --include-ignored --skip post::lines::global::
    unzip -p docs/results/crossed-localization/inputs.zip feature.json > "$work/input.json"
    cargo run --release --locked --offline --example post_uspline -- "$work/input.json" --global

Set the shell variable work to an existing scratch directory first. The example prints the
minimum orders separately from the working-face totals. Omitting the
flag leaves the existing modes unchanged.
