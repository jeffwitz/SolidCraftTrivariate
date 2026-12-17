# Coupled sketch rails before volumetric partition

**Capability · optional.** `mixed_sweep::coupled::plan` takes the
[direct construction](direct-uspline.md) inputs. `coupled::from_operations`
uses the same operation reader. Both return a direct plan suitable for
`Plan::global`. The two-interval wall ordering, perpendicular through
and blind cuts, support identities, depth, clearances, tip and upper
perimeter fillet rules are unchanged. Extra operations, including an
unsupported treatment, refuse. The primary kernel, stored body, plug-in,
mechanical spaces and previous constructors keep their existing routes.

## Keep the design events

Use the original synchronized abscissae and certified direct fit as the
starting point. Retain the **source branch** of each low and high graph
after sorting, even if several spans come from the same sketch entity.
At each station keep position and the two outside handles of the
surrounding run. Leave exact lines untouched. Continue a rail if both
pieces belong to the same monotone source branch with a finite graph
slope, or if both source endpoints coincide exactly and have the same
finite slope in the common projection. Check this using rational
derivatives before rounding. Projection extrema start and stop rails.
A snapped position, common label or visually small angle never supplies
the proof. The through and side sweeps are tested separately. The two height
rails supply one taper thickness, used as a speed by the neighbouring
sheets. A source kink on either side ends the proposed height run on
both sides. This conservative test may keep a fitted slope discrepancy
on a smooth opposite wall. It avoids forcing the thickness prescription
to carry a kink through that new smooth run. It cannot guarantee that
the final extraction preserves every order on arbitrary inputs.

## Choose a common derivative

For incoming and outgoing cubic controls A and B let
k = (Bx[1] − Bx[0])/(Ax[3] − Ax[2]). It is strictly positive.
For both coordinates compare the first and second differences with
factors k and k². Retain an existing C² join. Otherwise extend on
each side over existing C² runs. If the abscissa second differences
match, try the [clamped solve](direct-uspline.md) on their union.
The coordinate metric is recovered by successive multiplication by k.

If this fails or the projection has unequal accelerations, try a
shared slope of the ordinate against the projection. Try the source
proposal, mean of the fitted slopes and each fitted slope, in order.
An internal source slope is proposed on the same dyadic grid as the
original synchronized fit. Set both adjacent handles by multiplying the
new slope by the corresponding signed abscissa handle. Reclamp each run
separately. Its outside derivative stays fixed. Process in increasing
abscissa. This bounded search can miss feasible solutions.

## Reprove before use

For every changed cubic, test the original homogeneous Bernstein bound
relative to the source under the monotone cubic parameter correspondence.
The limit is APPROX/2 per coordinate on quantized input. When the convex
hull test is inconclusive, simultaneously bisect the correspondence and
the two proposal coordinates by exact de Casteljau, up to three times.
All children must pass. These are proof intervals only. Reject the
whole candidate atomically if any interval fails. If all proposals fail,
keep the already certified join. The changed fitted profile may differ
from the direct one. The bound is against the sketch, with no bound
on displacement of a near-tangent intersection or on derivatives.

Keep the round plan and redo the ordered-coefficient, material coverage,
orientation and incidence checks of the [mixed sweep](mixed-sweep.md)
before returning a plan. The exact conic round, taper prisms, contact
degeneracies and analysis status of that construction apply. The plan
has no additional stations. The later [global extraction](mixed-global-net.md)
can add working elements. Count continuity on its scalar columns.
Smooth sketch traces alone do not prove a global spline space of a
particular order. Fitted mechanical qualification is deferred.

## Reproduction

From a native history saved as input.json, use the same history twice.

    cargo run --release --locked --offline --example post_uspline -- input.json --global
    cargo run --release --locked --offline --example post_uspline -- input.json --coupled

Use the targeted branch tests and the paired tests in
[the protocol](../results/sketch-rails-protocol.md). T3 includes 50
generated instances of crossed circular cuts and ten reserved inputs,
both attachment orientations, translations, uniform rescaling, with and
without a round. Controls include an exact polygon, reversed parameter,
varying rational gauge, tangent, corner, gap, vertical tangent, invalid
depth or radius, and a passing and failing interior enclosure.

    cargo test --release --locked --offline --lib synchronized::graph::
    cargo test --release --locked --offline --test mixed_sweep global::rails:: -- --include-ignored --nocapture

The [paired study](../results/sketch-rails.md) also documents
the separate native-history regression for the through hole with
chamfer, pocket with round and rounded crossed cuts. Its operation
reader test checks a rotated, translated and uniformly enlarged
copy of the noncircular sketches, with and without the upper round.
