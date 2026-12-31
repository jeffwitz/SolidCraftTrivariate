# Capability · Whole rounded planar section certificate

## Admitted class

The operator accepts one nonempty list of rational homogeneous planar tensor
Bezier blocks. A block has positive degree in both parameters, a correctly
shaped control net `(X,Y,W)`, and strictly positive weights. The net is stored
with the second parameter varying fastest.

Each block must admit a strict positive-Jacobian certificate on its closed
parameter square. Interfaces are complete block sides with the same degree,
control points and relative weights, up to one exact positive homogeneous
scale, and opposite boundary direction. A complete side has at most two
incident blocks. Partial-side interfaces and zero-Jacobian contact rails are
outside this first admitted class.

The side-incidence graph must be connected. Its free oriented sides must form
exactly one outer contour and zero or more disjoint holes. Hole contours must
be strictly inside the outer contour and must not touch or nest.

## Inputs and derived topology

The public API receives only `&[RoundedPlanarBlock]`. It does not accept a
caller-supplied adjacency graph, outer contour, hole list, or coverage claim.
It performs these steps:

1. Validate block shape and reject duplicate normalized block nets.
2. Certify the exact rational Jacobian numerator positive on each complete
   block, using a common integer denominator and the shared Bernstein
   subdivision proof.
3. Extract the four oriented sides from each block. Normalize each homogeneous
   side by one positive scale, compare its full control net in both directions,
   reject more than two uses or same-direction incidence, and derive connected
   components.
4. Take sides used once, join their exact projective endpoints into closed
   contours, and classify the contours by signed orientation.
5. Reuse the exact curved-skeleton separation proof for contour simplicity,
   disjointness and nesting.

The proof uses the planar degree argument: positive local Jacobians count each
block preimage positively; equal shared sides cancel with opposite direction;
the remaining boundary winding is one inside the certified section and zero
outside. Therefore a certified point is covered once, and no two block images
overlap in their interiors.

## Refusals

Malformed or duplicate blocks, a nonpositive or indeterminate Jacobian, a
side with more than two uses, same-direction shared sides, disconnected block
groups, nonmanifold or open free-side graphs, multiple outer contours,
self-crossing/touching contours, and invalid hole nesting refuse. A block
whose proof exhausts its node/depth budget is indeterminate and never
certified.

The operator requires whole-side equality. A control point or weight that
differs by one exact unit does not count as a shared side. A one-unit gap,
overlap without a shared side, a duplicate block, and a void touching another
contour are near-miss refusals.

## Exactness, regularity and diagnostics

The operator acts on the rounded rational block data supplied to it. It adds
no geometric tolerance and makes no repair. All incidence and boundary
comparisons are exact over the rational coefficient field. It certifies
strict positive Jacobian on every closed block and a simple, disjoint,
properly nested section boundary. Singular maps are refused in this version;
they require a separately qualified analysis profile.

The reported `maximum_control_polygon_aspect_ratio` is the maximum, over
blocks, of the longest to shortest side control-polygon length. It is a
rotation- and scale-invariant floating-point diagnostic only. It never gates
acceptance, even when it is very large or not representable as a finite
number.

## External audit input

`examples/certify_rounded_planar_section.rs` reads a text JSON file and prints
`CERTIFIED` or `REFUSED`, including the maximum aspect diagnostic on success.
The file is an audit harness, not a SolidCraft recipe, persisted body, or
versioned product schema. It contains a top-level `blocks` array; each block
has `degrees: [p,q]` and `controls: [[X,Y,W], ...]` in the storage order above.
Exact coordinates may be JSON integers or strings of the form `n/d`.
For example, run:

```text
cargo run --example certify_rounded_planar_section -- tests/fixtures/rounded_planar_section/single_square.json
```

## Qualification

The tests include 50 seeded connected rectangular sections and 50 seeded
two-block sections with a curved rational shared side. Both generated groups
include translations, quarter-turns, positive rational scale factors, and
different positive homogeneous gauges. A connected ring checks a derived hole.
Refusals cover duplicates, disconnection, overlaps, one-unit side mismatch,
three-way incidence, and a void touching the exterior contour. Rational local
orientation is tested with positive and reflected nets. Sampling does not
participate in the certificate.
