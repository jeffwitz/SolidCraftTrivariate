# Do the offset results survive integration on the native walls?

**Yes on the four measured profiles, at both orders.** Correcting the source
of the physical boundary did not materially reduce the mechanical error.
This is a test of domain provenance and consistency on one known model, not
a general certification of a new solver or a stress bound at a sharp edge.

[Freeze](native-offset-thb-protocol.md) `d7d88cd6` · [Replay and tests](../../scripts/experiments/native_offset_thb/README.md)
· [Scores](native-offset-thb/metrics.json) · [Raw tensors](native-offset-thb/stresses.npz)
· [Independent flux check](native-offset-thb/surface.json) (addendum `943d3295`).

## What the boundary now controls

Same stock, two intersecting spline subtractions, blind floor, outer R2,
0.25 mm front opening bevel, original native feature `5d015001…`. Replay
all edits, match the body digest and the exported STEP (only timestamp
normalized). No new approximation is fitted to the entrance. The source
remains the [audited native design](opening-bevel-fit.md), **not** an ideal
unquantized tool. The [separate sweep and offset checks](../capabilities/transverse-profile-cut.md#whole-lateral-opening-on-a-synchronized-sweep)
are not a single cumulative micron bound. STEP identity checks provenance;
it alone cannot validate a quadrature rule.

1. [Read the actual parent nets](../../scripts/experiments/native_offset_thb/native_domain.py)
   through boundary regions. Select by role and extrusion geometry. Recover
   66 through-wall XY and 72 lateral XZ cubic pieces with constant weights;
   check the section chains against the wall projections throughout the
   body. Recover both rows of each ruled chamfer span. At a given entrance
   depth interpolate **between the native rows**, not between samples of an
   ideal normal offset. Read the rational perimeter fillet meridian, integrate
   with its height derivative, and verify floor and platen extents. Use the
   native through profile for both integration and the prescribed top mask.
2. Retain the positive material interval product only where these two
   orthogonal, synchronized subtractions permit it. Split at native arc
   events and carrier knots. No negative volume corrections or CAD edits.
   The original design supplies lengths and frame; this adapter is not a
   general shell classifier. The older `513`-sample path is still available
   for reproducing the [earlier study](offset-thb-dirichlet.md) only.
3. Keep the two smooth cubic correction charts and the bulk approximation
   fixed. A cubic approximating the sketch is not necessarily the actual
   wall, even a little behind the bevel. At every angular quadrature station
   [solve the two-coordinate intersection](../../scripts/experiments/native_offset_thb/wall_cut.py)
   `F(u,r*) = C_native(t)`. Nearest samples are Newton seeds only. Clip the
   first radial quadrature interval at `r*`, updating weights for both
   self and cross work. If negative, continue the first polynomial piece
   slightly; if positive, remove the void. This is a restriction of a smooth
   field to the real wall, **not** a refit of the boundary or a C0 row imposed
   at each native arc join. The correction still stops before the intersection
   on the left and at the floor on the right. Bulk only on the lip and round.

## Three different verification questions

**Domain and integration.** The independent reference integrates the native
volume knot boxes. The new interval code uses the native boundary generators.
As a separate post-mechanics check, [surface flux](../../scripts/experiments/native_offset_thb/surface_check.py)
uses all 626 oriented regions, their partial domains and surface knots, no
volume maps for quadrature. For unit-box coordinates `t`, monomial `m=t^a`,
box lengths `L` and direction `i`, integrate `m t_i L_i n_i/(a_i+1)` on the
rational faces by q12. Directional signs follow parent axis order and face
side. Compare each of three fluxes for each of ten total-degree ≤2 moments
against q9 interval integrals. Largest absolute disagreement divided by
volume: 3.20e−11 or less; spread among fluxes below 2e−15 of volume. These
are **global** checks, not a cut-leaf moment assembler or proof of coverage.

| Method | Volume mm³ | Top area mm² | Bevel removal mm³ |
|---|---:|---:|---:|
| Native knot boxes q16 / native flat reference | 166926.194295545 | 3066.947842 | 2.795922642 |
| Native surface flux q12 | 166926.194295545 | 3066.947841927 | — |
| Former sketch intervals q9 | 166926.145040 | 3066.947000 | 2.795946 |
| Native intervals q6 | 166926.195000462 | 3066.947853521 | 2.795928947 |
| Native intervals q9 | 166926.194300875 | 3066.947842057 | 2.795922642 |

**Maps carrying the displacement.** [Exact check](../../scripts/experiments/native_offset_thb/chart_check.py)
on the binary64 control nets interpreted as rationals, not a claim about
floating-point evaluation. Include the radial extension `[-1/1024, 0]` in
the first polynomial span, through active end 0.5. Obtain each tensor Bézier
net from exact B-spline pieces by endpoint values and derivatives. On each
closed span both partial derivatives are convex combinations of scaled forward
differences. Every pair of differences has the correct strict oriented cross
product. Lower bounds for the oriented section determinant in **local unit
span coordinates** exceed 0.08179 and 0.10486 mm² respectively, 128 patches
each. These are not condition numbers. The axial factor is positive.

The neighboring nets agree on each edge. Each rim arc has a strictly monotone
projection. Exact separating directions distinguish its control hull from
all other rim hulls, allowing only the common endpoint for neighbors. Thus
the rectangular chart has a simple boundary. The planar degree is one in
absolute value inside and zero outside; all local contributions have the
same sign, including at the internal angular join (nonzero common tangential
derivative, opposite material sides). The only nonsmooth internal seam is
that angular join; other knots are smooth. This excludes multiple sheets
for the two extended charts. Stock and opposite-tool clearance and disjoint
chart extents are checked separately. No such conclusion is inferred for
arbitrary native singular cells or an arbitrary rebuilt atlas.

**Intersection and analysis.** The cut itself remains numerical. At 5760
angular stations across both orders, the maximum intersection residual was
below 4.6e−14 mm; radial limits ranged from −3.61e−5 to +1.80e−5 in parameter
units (rounded outwards). Independent X-graph classification on both sides
and at four points towards the interior passed. This does not certify
continuous uniqueness of all fibre/wall intersections. The readout uses
unchanged stations away from the narrow extension, not a postprocessor
for arbitrary probes on the wall. The two-sided seam diagnostic concerns
the original chart and its extinction surfaces, not a stress error bound.

## Matched service comparison

Use the previously marked level-2 hierarchy and six Y knots, no re-marking.
Aluminium, 70000 MPa, ν=0.33, fixed base, flat top `uz = −1.235415760 µm`,
tangents free, no pressure. At both orders the same 838 normal coefficients
are prescribed, including three weak supports. The independent [FEM Uref](dirichlet-crossing.md)
was reused (989443 free, 4490.425627 N). No new FEM solve. All four physical
lines were excluded from solving; this part and the previous scores were
known. Numbers are raw relative station von Mises norms in percent. The
relative scalar energy error equals reaction error under this loading.

| Domain / field | q | Free | Reaction N | Error % | A .5 | B .5 | A 1 | B 1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Earlier bulk | 9 | 81467 | 4534.004 | 0.9705 | 1.2731 | 1.2151 | 1.1696 | 1.2141 |
| Earlier hybrid | 9 | 88307 | 4533.933 | 0.9689 | 0.8637 | 0.7834 | 0.9085 | 0.8617 |
| Native bulk | 6 | 81467 | 4534.023 | 0.9709 | 1.2731 | 1.2153 | 1.1696 | 1.2143 |
| Native bulk | 9 | 81467 | 4534.013 | 0.9707 | 1.2730 | 1.2151 | 1.1696 | 1.2142 |
| Native hybrid | 6 | 88307 | 4533.952 | 0.9693 | 0.8638 | 0.7840 | 0.9081 | 0.8616 |
| Native hybrid | 9 | 88307 | 4533.942 | 0.9691 | 0.8636 | 0.7835 | 0.9085 | 0.8618 |

Both arms pass at both orders, including equilibrium, trace, sensitivity,
all four amplitudes and both primary locations. Primary hybrid q9 peaks
4.46746 and 4.43903 MPa, 0.05045 mm from the respective sampled FEM peaks;
bulk hits both stations. Hybrid full-tensor errors 1.51–1.67%. Across q6/q9
line changes below 0.004%; q9 hybrid raw tensor changes from the earlier
hybrid below 0.0019% on these lines. With 6840 extra unknowns, both primary
norms improve at both orders versus simultaneous bulk. No cost advantage
established. The 1% reaction pass remains narrow.

**Not established:** local accuracy at the entrance, blind floor, actual
crossing or round. The nearest existing line is 5.5295 mm behind the opening.
New matched, mesh-refined FEM probes are required there. Keep earlier failed
near-budget and skin gates unchanged. No production solver or default change.
