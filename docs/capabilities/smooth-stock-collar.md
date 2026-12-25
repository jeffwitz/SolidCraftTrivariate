# A polygonal core inside a smooth perforated rim

Scope is the optional column planner on quantized inputs. A column has a
simple smooth curved outer loop and one or more cavities. The standard
cuts can form narrow sectors between a distant opening and the curved
boundary. Separate those two layout decisions with a ring of charts.
No circle detection, change to a source clock or geometric fitting.

## Proposal

1. Subdivide convex spans at exact parameter halves. Require smooth
   oriented tangent joins and a strictly convex polygon of endpoints.
   Each positive-weight outer net must lie on or outside its chord.
2. Contract this polygon towards its vertex mean at a bounded set of
   dyadic scales. Require every control point of every opening strictly
   inside all oriented half planes of the proposed core.
3. Propose separators and hole spokes with the existing polygonal ring
   planner. Restore the exact curved exterior. Install the subdivided
   core edges and radial connections as internal cuts. None is a
   physical wall or new design feature.

## Certification and limits

A frame is a proposal only. Require complete oriented material cycles,
paired cuts, certified positive chart Jacobians, planar skew, one
height-dependent P1 pass, native storage and full interface audits.
No threshold changes. Failure to find a valid layout, unresolved contact,
excessive cost, overflow and unsupported maps can still refuse. The
existing geometry, regularity and analysis decisions stay separate.
No solver admission or change to locked replay.

`cargo test --profile iter --offline --locked --test smooth_stock`
checks the public off-centre bores, seeded translated, quarter-turned
and scaled disks, independent material membership and volume, and
tangencies. Use the independent host comparison in
`scripts/check_external_overlay.py` for the public history pairs.
