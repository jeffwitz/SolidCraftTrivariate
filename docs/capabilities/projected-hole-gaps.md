# Oblique gaps between opening profiles

The optional column planner retains its first coordinate separator.
When neither axis separates the group and the current outline consists
of affine edges, also consider exact oblique gaps. This applies to
polygonal stock and to the internal polygon of a smooth collar.

## Construction

Rank directions between control box centres by squared distance. Try
up to sixteen nonzero pairs. On affine stock also compare the quadrant
diagonal of each pair. Project all openings in the group onto
each direction using exact arithmetic. For bounding only, subdivide
curved spans through three midpoint levels. Positive homogeneous
weights enclose each subspan inside its projected control interval.
Use a strictly open gap in the sorted union, with a rational point
on the segment between generating centres. Search denominators up to
128. These are search limits. There is no acceptance tolerance.

For the additional layouts on affine stock, rank all surviving proposals
by the planar distortion bound. The first planar pass alone can have
very short spans that fail the axial grid check. Neither the ranking nor
the direction search retries a failed height-dependent check. A smooth
collar uses the centre direction in its existing ring search.

Cast opposite perpendicular rays to candidate straight walls or earlier
cuts. Require exact collinearity and positive progress to each endpoint.
The original profiles keep their clocks and span intervals. The gap
is a necessary clearance check for this proposal. Certify the resulting
arrangement with the existing oriented boundary, cut pairing, positive
chart Jacobians, single physical-height refinement, cost, storage and
native interface checks. Unresolved pairs, contacts and failures remain
refusals. No change to lock replay, host or solver admission.

## Tests

`cargo test --profile iter --offline --locked --test projected_gaps`
checks cavities overlapping in both coordinate projections, with
translations, quarter turns, scales and depth changes, and a tangent
near miss. Also combine a counterbore with a second through bore in a
smooth disk. Verify material and volumes independently. See
`scripts/check_external_overlay.py` for the nominal SolidCraft replay.
