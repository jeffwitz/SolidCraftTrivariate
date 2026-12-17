# Two integration domains on exactly the same immersed THB space

Freeze before new mechanical measurements. Start at c9ec9d29. Use the
[previous input hashes and P5 reference](mixed-support-fem-protocol.md).
One known part, two orthogonal cuts with the perimeter round. The
first section at Y = −19.4705 mm is primary. Reserve Y = −14 mm as the
transfer check until the evaluation code is committed. Both have been
seen in earlier studies. No parameter tuning, generalization, cost or
convergence-rate claim.

## Controlled comparison

* Use the original [depth-five result](physical-thb/result.json.gz),
  SHA-256 c650a2d7027dda44c28387638e20621fdf8b688432494108f576d89d25236401.
  Keep its floating frame including the small rotation, axis order,
  five transverse masks, leaf ordering, C¹ Q2 extraction, 0.001 support
  rule and actual reduced basis. Rebuild the extension and clamp operator
  from the original 622 charts at q16. Check one common operator by digest
  throughout. Require 26,793 leaves, 65,970 free components and reproduction
  of the original energy and coefficients to 1e−8 relative. Report any
  difference in the active set if the threshold were applied afresh.
  Never silently change basis. Keep shared coefficients on both sides.
* Rebuild the rounded direct mixed plan from the same operations without
  the cached body. Require identical partial and restored strip streams
  as in the [local study](mixed-local-strips.md). Keep all 449 pieces
  and partial joins. Use their actual section bounds, including the two
  tapered closures and the rational rounds. Check integrated volume
  and loaded area against the mixed plan to 1e−7 relative. Do not copy
  old loads. Integrate the same −1 MPa traction on each actual flat end,
  with the same full base clamp, E = 70000 MPa and Poisson ratio 0.33.
* Use the existing physical THB composite panel rule at q16 for both
  domains with the same Rust integration helper, assembly and MKL solve.
  Check q10 against q16 on the fixed space for both domains, keeping
  face order 16. Cached original q10 and q16 moments are permitted if
  checked against the reproduction. Record calculation and sampling
  separately. Count any reused work explicitly.
* Compare the two fields at identical physical points in common material
  with the existing whole-solid FEM P5 (995,340 free components, original
  calculation 105.78 s). Reuse the archived inversion-checked P5 tensor
  and the previously checked maps. No reference values enter the solve.

## Decisions

Apply the [published stress criteria](physical-thb-protocol.md) on both
domains. Require all 2,224 samples per line. At 0.5 mm on each plane
require relative discrete L² von Mises and peak magnitude errors at most
5%, same winning tip and at most 0.75 mm motion. At 1 mm require both
5% bounds. Location is diagnostic because the first FEM location is
unresolved there. Report tensor errors and the actual inter-atlas
differences. Require energy within 1% of P5, area and volume within
0.1%, residual and force imbalance below 1e−8. Require q10 to q16 line
L² changes below 2% and energy change below 0.2%. Separately check each
common raster for retention of the FEM maximum, peak within 10% and
motion at most 0.75 mm. No claim about a limiting wall or volume maximum.

Call the transfer successful only if both q16 solutions pass all these
checks, their energy difference is below 0.2% and every inter-atlas
von Mises profile difference is below 2% relative to the earlier q16
field. Keep failures and report any refusal. These tests qualify neither
a global U-spline displacement space nor automatic refinement on a new
part. This is a fixed-depth transfer, not a new depth study.
