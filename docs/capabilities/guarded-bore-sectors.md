# Capability: one set of guarded bore rails

Use one Rust generator (`circular_polygon::sector`) for the angular
half-sectors of circular polygon prisms, finite-depth bores and shoulders
of counterbores. The square guard retains its own sides and radial weights
in `sketch_bore_chart` but uses the same oriented circular rail. The
admitted geometric domains, feature order, names, STEP contracts, refusal
limits and material audits of the recipe builders are unchanged. This is
not a new route or permission to replace a legacy constructor with a
station sweep. No tolerance, solver admission or map-class change.

## Identities

For quarter coordinate `s` in `[0,1]`, use the homogeneous circle
`2 (r (1−s²), 2 r s, 1+s²)`, the straight diamond edge
`2 (g (1−s), g s, 1)` or its inner variant with `r` for `g` and last
component 4, for a diamond of half-diagonal `r/2`. Reflect **and** reverse
on odd quadrants to pair unequal endpoint weights; rotate the separate
bilinear core with no reflection. Restrict both rails by the same quadratic
midpoint formula with factor four. In a layer at `z` in a prism of height
`h`, centre `c` and shift `d`, lift the planar numerator `p` and weight
`w` to `(h (p+c w) + z d w, h z w, h w)`. This map is linear in the
homogeneous coordinates. Half restriction therefore commutes with the
lift; endpoint interpolation in the last direction yields the same net
as lifting directly at both elevations. The whole fixed-gauge prism uses
`z = 0,h` and omits the common factor `h`; do not normalize it. Slabs
retain the [primitive gauge](whole-net-storage.md).

The shared `exact::linear_layer` also slices the surrounding prism and
the material of countersinks, rejecting a missing endpoint or an invalid
height interval. The tangent-based `rational_sector` retains its angle
threshold and formula; it shares only `exact::quadratic_half`. Arithmetic
uses the bounds of the input integer types before the existing checked
storage conversions. Proofs of angular order, interfaces and admissible
stock remain with the family audits. In particular, the shoulder and sink
audits reuse comparator prisms only after the interval audit has checked
their reference geometry. The latter computes its own expected sectors,
as does the shoulder audit for pilot sectors.

## Engineering controls

`cargo test --profile iter --offline --locked --lib circular_polygon::sector`
checks 50 deterministic cases and rotated, translated and scaled copies,
both gauges and all half-quadrants against the independent polar and line
polynomials at five exact angular values per half and both endpoints of
each linear direction. Also check restriction commutation including signed
input limits, core ordering through the interval audit, and near misses.
Run `circular_polygon`, `circular_polygon_audit`, `counterbores`,
`counterbores_audit`, `countersinks`, `interval_bores`,
`interval_bores_session`, `sketch_bore_chart` and `rational_sector` as
integration targets. These are engineering checks, not a coverage claim.
