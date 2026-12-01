# M8 blocker: closed circular cap rims

## Status

The public edge-treatment request path classifies both rims of a circular
through-bore as class C and returns an atomic typed refusal for the selected
rim. No fillet or chamfer geometry is accepted for a closed circular chain.

## Reproduction

```sh
cargo test --release --test edge_request_preflight circular_bore_rims_have_an_independent_volume_oracle_and_typed_closed_chain_refusal
cargo test --release --lib rational_circular_nurbs_offset_remains_exact_and_curved
```

The first test builds a 40 by 40 by 12 mm prism with a radius-5 mm exact
rational circular through-bore. It checks the source volume against
`(40^2 - pi*5^2)*12` using independent integration of the stored block maps,
finds both class-C bore rims from lineage, and confirms that the request
returns `UnsupportedEdgeClass` without changing the operand. Each rim is
partitioned into multiple boundary edges. The second test confirms that the
existing planar NURBS adapter can construct an exact offset for a rational
circular span; it does not construct a 3D treatment.

## Obstruction

`construct_treat_edges_geometry` admits one open chain with one straight
segment, and `apply_single_affine_cap_edge` accepts only one affine source
block. A bore rim is closed and spans several partition edges. The current
implementation has no construction that assembles the per-span offset
traces, creates the complete toroidal or chamfer band, and copies each shared
trace to both adjacent blocks before re-auditing the whole complex. The exact
2D offset primitive does not provide these 3D topology and coverage steps.

This is a construction gap, not an offset-curve failure. Removing the guard
would admit geometry without proving closed-shell conformity, material
coverage, or the treatment volume, so it is not a safe workaround.

## Next implementation

Add a closed-chain constructor that consumes the lineage-resolved ordered
boundary spans, uses the certified planar offset output for each source span,
constructs the treatment strip once per shared span, and sews it into the
neighboring blocks with identical traces. Qualify both convex fillet and
chamfer volume against independent circular formulas and rerun the complex
audit before enabling the request path.
