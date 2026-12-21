# Crossings of rational graph openings

Kind: Capability. Rust geometric test extending [orthogonal crossings](orthogonal-crossings.md),
not a general intersection of arbitrary NURBS cylinders. Same explicit library entry,
stock, recipe, native format, owner identities, budget and edit contract. No host
rollout, field or stress qualification and no approximation of an intersection.

## Admission

In the orthonormal frame of the selected entry, each through profile in XY and
the blind profile in XZ may replace either longitudinal edge of its rectangle by
one positive-weight rational Bézier graph with the same two endpoints. The end
segments remain affine. The homogeneous controls must prove that X is affine in
the source parameter (possibly reversed). The two tools can have different
X extents, orientations, weights, degrees and curvature. No common knot clock is
assumed. This is exact on quantized sketch data. Exclude turns, extra spans,
ambiguous entities, end treatments and any change of the order of the stations
inside a slab. In particular a blind floor can split between wells, but cannot
cut through a curved rail between its endpoints. No sampling or implicit conversion
of an unsupported curve to a chord.

## Construction and proofs

Start with the exact reference rectangles as **coordinates**, not a second solid.
Cut X at every endpoint. Restrict each active graph to this slab, extending its
ordinate by its common endpoint value elsewhere. At fixed X the resulting Y and
Z stations must be strictly increasing, including in the void. Interpolate between
consecutive stations. This defines an orientation-preserving bijection of the
whole stock: invert X, then invert the two increasing piecewise linear maps.
It preserves each cutter predicate, hence all material, closure and every incidence.
At a seam the shared curve is `(x, y_i(x), z_j(x))`. The exact graph restrictions
have affine X, so inherited sketch subintervals retain their original speed.
At each end of a tool its own rails return to their nominal positions. All
station continuations agree at slab ends. Keep the same C0 axial knot runs and
oriented interface and owner audit; compare every extracted net in common gauge.

Use a common positive weight polynomial on each slab. In local unit coordinates
`J` has diagonal `(dx, dy, dz)` and only two possible off-diagonal entries
`J_yu`, `J_zu`. Enclose widths by the Bernstein ratios of adjacent differences
and slopes by the rational derivative enclosure. Specifically, bound the absolute
row and column sums of this triangular matrix and its inverse. The product
of all four bounds dominates `κ₂(J)²`. Require positive lower widths
and `κ₂ ≤ 50` on **closed** extracted spans. An inconclusive bound, unsupported
degree, unrepresentable common gauge, lost owner, changed connectivity on edit or
failed trace check refuses atomically. No automatic repartition. No change to
U0-R, the wide cubic path or analysis defaults.

## Qualification

At least 50 seeded multi-well instances and named partial, serial and split-floor
crossings with translations, rotations and uniform scalings. Check original rational
sketch equations independently on the stored parent maps, material coverage,
interfaces, identities, reopen, edit and refusal. Check STEP externally against
independent moments of the cutter union. No timing, radius-range or stress claim.

### Replay and checks

```sh
cargo test --locked --offline --release --test graph_crossings \
  --test orthogonal_crossings --test transverse_profile_history --test canonical_sweeps
```

The five named examples include four openings in a single stock with a
partial crossing, two serial wells and a floor in three pieces. In the
staggered variant the second well starts inside the first well's X range.
The intersection of the first well with the blind cut continues across a
change in the degree of the parent coordinate. Test the covering of each
joint by the two original sketch IDs, not a count of unrelated edges.

The generated and named tools use independent cubic nets for
`c + h t(1−t)/(1 + m t(1−t))` with affine abscissa. A lattice oracle checks
reference material and face owners. Read each saved homogeneous control net
directly. For degree `p` the equation of a rail after clearing its quadratic
denominator has degree at most `p+2`. Check `p+3` distinct rational roots
in integer arithmetic to prove identity, not proximity at sample points.
The equal transverse weights and degree-one transverse spans extend this
check to the full map. Exercise translation, rotation, scaling and a combined
oblique placement. Repeat the strict determinant check on the combined part,
check picks and reversible edits after reopen, and refuse a hidden touch,
interior crossing, nonaffine abscissa, uncertified shape or stale control net.

The aligned and staggered wells are two **independent compilations**, not
an accepted well-translation edit. The displacement of a well can introduce
new slabs and change incidence. Only height and side depth are editable here.
The degree change is in the parent map along X, not necessarily in the
minimal representation of the joint. On both sides it restricts the same
two sketch functions. Do not infer field continuity from that fact.

In the two four-well examples the curved joints cannot be planar. Each
nonconstant ordinate is a constant plus a nonzero multiple of `1/D(x)`,
where `D` is quadratic. The two denominators have different symmetry axes
(the midpoints of the sketch edges), so they are not proportional. A plane
relation on an open interval would give an identity after multiplication by
both denominators. Its degree-five and degree-four terms first force the
affine part to vanish; the remaining two quadratics are independent. This
is a property of the test profiles, not an admission predicate.

For STEP, first build `build/sweep-occt` as in the
[orthogonal checks](orthogonal-crossings.md#replay-and-independent-checks), then run:

```sh
SCT_SWEEP_OCCT="$PWD/build/sweep-occt" cargo test --locked --offline --release \
  --test graph_crossings -- --ignored --exact exchange::occt_graph_crossings --nocapture
```

The separate readback requires one valid solid with one shell per reopened
revision. Compare volume and centroid with numerical integration of the
original sketch equations by inclusion-exclusion. This comparison checks
interchange, not map regularity. Outputs are under `build/graph-step-cases/`.
No external reader is needed for the native construction or replay.
