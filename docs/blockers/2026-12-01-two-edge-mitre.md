# M7 blocker: two-edge cap mitre

## Status

Blocked on `luna/edge-treatments-night` after two general request/construction
routes were exercised. No production geometry is accepted for the junction.
Single-edge class-C and class-V operations remain available on their qualified
single-block witnesses.

## Reproduction

The focused kernel checks are:

```sh
cargo test --release --test edge_request_preflight two_successive_corner_edges_are_refused_without_changing_the_first_treatment
cargo test --release --test edge_request_preflight design_vertex_junction_is_a_typed_atomic_refusal
cargo test --release --test mitre_corner
```

The first request treats the cap edge between the two adjacent outline entities
`a` and `b` on a rectangular prism. It succeeds. The subsequent request for
the neighboring cap edge returns `UnsupportedEdgeClass`; the returned
`previous_model` is byte-for-byte equal to the first treated model. A direct
design-vertex request returns `JunctionUnsupported` and preserves its input.
The existing two `mitre_corner` tests pass, but exercise the explicitly
test-only z-sliced witness.

## Obstruction

`SelectionTarget` can identify one edge pair, one face, or one design vertex.
The vertex path is currently an explicit typed refusal. A face that expands to
multiple chains is refused as an unsupported crease count. The current
production constructor then requires one selected chain, one segment, one
block span and a single source block. After the first edge edit, the adjacent
edge is on the audited multi-block result, so the local constructor cannot
apply it without a generic block-complex propagation path.

`prepare_convex_corner` prepares a two-span collapsed corner in an extruded
section. It does not construct the shared three-dimensional mitre boundary
between two cap-edge treatment tiles. The existing slice-based witness builds
separate horizontal section sectors and uses their z-dependent subdivision;
the night specification N1 forbids this as production because neighboring
blocks would receive nonconforming parameter traces. Reusing the witness's
sector builder would therefore violate the frozen construction contract.

The missing object is one common parameter-space corner map whose two boundary
traces are copied exactly into the two adjacent polar tiles, while the map's
material image covers the corner once. It needs a geometric injectivity and
coverage proof, exact shared traces, and an independent volume oracle before
it can replace either cap corner.

## Options to resume

1. Extend the request with an explicit pair of incident edge-chain identities
   resolved from one design vertex, then derive a shared parametric miter map
   and propagate its cut traces through both source blocks.
2. Generalize the local constructor to an audited multi-block corner complex,
   preserving one-time construction of the common trace instead of applying
   the two edits sequentially.

Do not use the test-only horizontal-slice construction in production. Until
one of these constructions is implemented and independently audited, the
atomic typed refusals are the supported outcome.
