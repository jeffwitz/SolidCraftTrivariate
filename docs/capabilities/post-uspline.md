# Offline U-spline extraction on mixed sweeps

**Capability · experimental.** Convert a completed [mixed sweep](mixed-sweep.md)
to standalone rational geometry. The authoring path pays no extraction cost.
The Rust input is the builder's unmodified Atlas. Only its oriented mixed
Bernstein cells in world coordinates, weights and material incidences are
used. No control from the previous physical C² basis, solver, boundary
representation, host entity or file format is involved. No change to CAD.

The [curved hex workstream](curved-hex-analysis.md) first requires a qualified
conforming C⁰ space. This extractor is a geometry reference, not a blanket
admission of extraordinary stars or a displacement solver.

## Which U-splines?

We implement a restricted layout of the polynomial construction of
[Thomas et al., sections 2.3, 3 and 9–11](https://coreform.com/products/coreform-iga/reports/usplines/usplines2022.pdf#page=37).
Rational coordinates use this basis for four homogeneous components.
No claim of interoperability with a commercial implementation. A generic
Bézier decomposition alone supplies neither this basis nor its smoothness.

* Cubic boxes and degree-three triangles times cubic intervals. The
  orientation of each tip determines the order of its three rectangular
  traces. The triangle ends are free boundaries. Uniform degree eliminates
  degree transitions. For each direction first identify chart lengths
  parallel to a common face. A weighted union of intervals then imposes
  positive ratios on candidate smooth joints. Reject a ratio if an
  existing cycle forces another value.
* Start with C⁰. Consider complete box faces normal to the sweep, then
  height, then depth. Require Cartesian vertex stars including at the
  boundary. An incomplete product of incident octants, repeated octant
  or any incident prism forces C⁰. This conservative rule includes
  the creases at extraordinary edges and their ends in equation (114).
* Reserve every element incident to a vertex of a smooth face for that
  direction. Hence strings in different directions have disjoint stars.
  At a continuity drop, the perpendicular smoothness in algorithm 2 is
  zero and parallel degree is three. The maximum tail contains just one
  face, with terminal index zero. There is no truncation by reduced
  smoothness. A tail ending at a fully creased edge has order zero.
  Perpendicular transition heads cannot share an edge. A transition
  within one sheet runs across edges parallel to its origin, so turns in
  the sheet cannot produce intersecting perpendicular heads. This is a
  sufficient restricted layout. The greedy order need not be optimal.
* In the C⁰ quotient every regular transverse site has one cubic string
  through a smooth joint. Different strings can share a C⁰ endpoint.
  A higher derivative condition also constrains coefficients on the
  edges of that face. Use the highest incident order once per shared
  site. Inconsistent neighbours or scales refuse. There is no global
  change of variables from the earlier deformation space.

## From the atlas to a standalone net

1. Recover both station charts from their exact material windows. Transport
   cuts in both directions to closure in a temporary partition. Bound the
   number of elements before extracting. Preserve parent and subdomain.
   Restrict homogeneous Bernstein rows with de Casteljau and elevate exactly.
2. Recover the quadratic denominator W of a rounded sheet. Carry it across
   the sheet, multiplying neighbouring linear fibres by W in all four
   components. This changes their gauge while preserving every point.
   Compare all four components on each identified face in oriented order.
   No welding by proximity. Refuse a missing or duplicated match, a gauge
   conflict, an unsupported degree, an unhandled prism fan or budget overrun.
3. Identify the shared C⁰ coefficients. Write the five consecutive
   homogeneous rows around a knot as A,B,F,D,E and let t be the left
   fraction of the combined lengths. Find t from the first nonzero
   derivative component. Require 0 < t < 1 and check every component at
   all sixteen sites. First derivatives agree exactly when
   F = (1−t)B + tD. Second derivatives additionally require
   (B−(1−t)A)/t = (D−tE)/(1−t). Failure of a jet test leaves the lower
   continuity in place. Never average incompatible derivatives.
4. Extract the normalized basis by solving the cubic strings analytically.
   A C¹ joint removes F. A C² joint also replaces B,D by the common polar
   value G above. At adjacent C² joints, express B between the previous
   G and this G with fraction (previous + left)/(previous + left + right)
   and D between this G and the next G with fraction
   left/(left + right + next). These are the cubic blossom identities,
   equivalent to inserting a simple or double knot to multiplicity three.
   With a C⁰ endpoint or C¹ neighbour use A or E directly. The resulting
   columns are the local minimal-support B-splines on each string.
   Each string spans its full constrained space by knot insertion, and
   the common endpoint functions are identified at C⁰ branches. Tensoring
   with the transverse Bernstein rows gives local independence. Prism
   interiors keep their ordinary Bernstein basis.
5. Check the dimension against the number of independent conditions,
   nonnegative sparse extraction, unit row sums, positive control weights
   and exact recovery of every derived homogeneous coefficient. Each
   element now needs only its extraction rows and global four-vectors.
   Divide by the reconstructed weight after Bernstein evaluation.
   A C⁰-only output is a valid limiting layout and carries no smoothness gain.

Geometric validity and regularity are inherited by exact restriction of
the **fitted** input. The original approximation envelope still applies.
The conversion neither repairs a singularity nor certifies the mechanical
space, physical stress, injectivity after moving controls or physical
C² across an arbitrary interface. No new geometric tolerance is used.

## Reproduction and limits

Run the [frozen protocol](../results/post-uspline-protocol.md). The T3
generator covers 50 pairs of diamond sketches with both depth cuts, before
and after a perimeter round, with translations, quarter turns and rescaling.
The test also exercises circular and spline profiles, a corrupted weight
and insufficient budgets. A separate multinomial evaluation verifies
coordinates inside each child, all active column jumps are checked on
smooth joins, and the original source remains immutable.

```sh
out="$HOME/solidcraft-artifacts/mixed-sweep/usplines"
mkdir -p "$out"
unzip -p docs/results/crossed-localization/inputs.zip feature.json > "$out/feature.json"
cargo test --locked --release --test mixed_sweep -- --include-ignored --nocapture
cargo run --locked --release --example post_uspline -- "$out/feature.json" --time
```
