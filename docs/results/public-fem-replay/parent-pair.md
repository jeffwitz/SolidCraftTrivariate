# Additional control at a shared parent boundary

The first comparison of the last two knot placements failed at the
stress check in `check_transfer`. The two placements had identical final
knots, degrees and displacement counts. The inverse map picked opposite
incident parents on 11 of the 270 interior and wall queries. The largest
stress discrepancy at these points was 0.006333 MPa. This discrepancy
comes from comparing a derivative on one side with one on the other.
At shared locations a common displacement does not imply a common stress.
The original observations, including both sets of addresses, stay in the
archive. The original componentwise check on coordinate-only queries
remains failed.

Before the additional two solves use this rule. Form one ordered list of
**all** parent and parameter coordinates from the two independent solutions,
including all contact and internal limits, the interior probes and the six
direct incident corners of each. Query the unchanged two fields at this
same list, including both addresses of a point with multiple inverses.
Check that the points coincide in space within the original inverse
tolerance, and that each field reproduces its own observations. Compare
every stress component and displacement on each **same side**, retaining
the original comparison with relative tolerance 1e-7 and absolute tolerance
1e-8. Also check the unchanged grid and count. Report raw disagreement
separately. Do not select the side closer to the meridian, smooth a value
or change any numerical threshold. This explanatory check is independent
of the original profile and interior accuracy gates.
