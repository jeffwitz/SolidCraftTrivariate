# Independent speed for the bridge between two sketch rails

Finite experimental construction, not a production route. The source branch
is `claim/residual-sweep-joins` at `396cdb5c`. The [protocol](independent-sweep-rails-protocol.md)
was committed at `ef3beaf3`, before implementation. The comparison is to the
**combined** construction in the [previous audit](residual-sweep-joins.md),
including its refit and exact joint elimination, not to the kernel default.
The archived input supplies the sketches, two cuts and upper round, not
reference surfaces or saved volume controls.

## What changed

**Sketch stage.** Start with the coupled retry. Remove the opposite-wall
veto for one more first-derivative pass on smooth source continuations.
At a genuine corner, clamp the runs on the two sides *separately* to the
two rational endpoint slopes of the quantized input. Do not equate them.
Preserve the other end handles, exact lines and all station values. Commit
both runs together only if the previous whole-interval Bernstein proof
succeeds on each changed segment (APPROX/2 per coordinate). The independent
readback derives the left/right pair from the original homogeneous handles
and checks it in the final working geometry. This is endpoint tangency,
not a derivative bound on the open arcs. The approximation enclosure is
still relative to the sketch, not the previous fit or an intersection.

**Interior partition.** In the original construction the transverse speed
of a straight layer was its width W = H − L. A corner in one wall then
spoiled the smoothness of the opposite wall's speed. Instead let S be
affine in projected position, interpolating W at the first and last box
sections of the taper. Use the same function on adjoining sheets with the
existing positive sheet scaling, including the previous rational collar
gauge. Test positivity even on the extrapolated part. The triangular ends
keep their original rule. At the interface with either prism, S = W, so
the entire height trace is unchanged relative to the new fitted sketch.

On the rounded case the two half-interval cubics now have **seven**
height ordinates. Relative to L, with h = S/6, these are

    0, h, 2h, (W+S)/4, W/2+h, W-h, W.

The interior divider is no longer the geometric midpoint W/2. Comparing
first and second differences on both sides gives C2 at that knot, zero
second derivative at the lower end and speed S at both ends in the full
interval coordinate. In the compact unrounded layout use a single cubic
with ordinates 0, S/3, W-S/3, W. No new logical volumes or working cells.

Check every Bernstein coefficient for strict height ordering. The original
box rulings are straight, with constant positive weight in that direction.
The new intermediate ordinates change only height. Positive Bernstein
averaging keeps each fibre strictly increasing and covering exactly the same
segment. Thus this inner step preserves injectivity, material and orientation
on the rebuilt cells. The old exterior sheets still use bounded positive
steps no greater than one third of their minimum width. Recheck exact
homogeneous face matching after the change. The existing collar degeneracies
remain; this does not certify a globally regular map or a mechanical field.

**Extraction.** Do not import a missing free-end prescription into a
partially occupied depth string. The first unguarded trial with the original
whole-group pivot policy gave 72 C0, 373 C1, 537 C2 and 5,638 controls.
Reject: four C1 and two C2 joins fell to C0. In particular 278 and 1026
lost depth continuity. The guard preserves the local restrictions already
supplied by actual neighbours.

The guarded Rust trial has 72 C0 before joint elimination. The old
whole-component policy recovers four of these, leaving 68. Some components
now contain both valid and signed substitutions. Try subsets in descending
cardinality inside each small connected trace group. Reject negative rows
or extra active columns. Check the combined substitution for exact geometry
recovery, independent local columns, positive weights, unity, connected
support, consistent sweep ratios and all previous derivative identities.
The right-side group admits 1014 and 1015 together even though the full
four-face substitution is signed. This finite search is not an efficient
algorithm for arbitrary group sizes or a global optimality proof.

## Results

The rounded run keeps the 449 source pieces, 554 working elements and 982
original joins. The maximum number of elements in one support is 16. The
[eight gains](independent-sweep-rails.csv) are 293, 294, 441–444, 1014 and
1015. Seven come from the smooth opposite wall and one from an interior
continuation. No original C1 or C2 is lost. All six sketch corners retain
their **two different original slopes** instead of the larger fitted turns.
The change in volume is −0.077893885 mm³ relative to the previous retry;
the coefficient of π is unchanged. This is not exact identity of the two
fitted solids. Only the internal reparameterization and basis substitutions
preserve the new fit exactly.

The four remaining targeted sweep joins (291, 292, 1012, 1013) now have
proportional geometric derivatives but the scalar extraction is still C0.
Do not count them as gains. The 28 projected-end joins have not been
removed. Smoothness of the new height speed does not reconcile opposite
branch directions at a shared tip. Future changes of the sweep topology
must compare the physical regions and not silently drop old face keys.

| Construction | Original joins | C0 | C1 | C2 | Controls |
|---|---:|---:|---:|---:|---:|
| Rounded combined reference | 982 | 74 | 369 | 539 | 5,616 |
| Rounded independent bridge | 982 | 66 | 377 | 539 | 5,566 |
| Plain combined reference | 414 | 53 | 107 | 254 | 4,212 |
| Plain independent bridge | 414 | 48 | 112 | 254 | 4,144 |

The held prefix gains 136, 200–202 and 452 with no loss. It has the same
volume difference and matches all six tangent pairs. It is not a second
independent design. No claim about general topologies, transfer, tolerance
on tangent angles between stations, stress, plugin or solver follows.

## Replay and readback

At `4c0c60c5` the isolated replay rebuilt the two references and both new
fits. Both reference probe dumps had the same SHA-256 digests as the earlier
replay. At `fc97cf73` the materialization commands below ran separately on
those dumps. Both final nets passed full local rank, exact homogeneous
coefficient readback on every element (554 and 277) and box scalar-column
checks. The rounded final dump reproduced the development result byte for
byte. The [runner](../../scripts/experiments/independent_rails/replay.sh)
now includes materialization. Use a fresh directory, a cached locked Cargo
build environment, Python 3.10+, Git, patch and unzip.

    work="$HOME/solidcraft-artifacts/mixed-sweep/independent-rails/isolated"
    scripts=scripts/experiments/independent_rails
    bash "$scripts/replay.sh" "$work"
    python3 -Bu "$scripts/materialize.py" "$work" bridge
    python3 -Bu "$scripts/materialize.py" "$work" bridgeplain
    python3 -B "$scripts/test_verify.py"

The last test includes deliberate interior-column defects and reversed
endpoint slopes. The `bridge*.data` raw dumps precede joint elimination;
`bridge*.final.data` contain the accepted control vectors and extraction
rows, not SolidCraft documents. The `bridge*.csv` ledgers compare every
original join. This is a private export of the experiment, not kernel
integration. No production code, tracked geometry, default or schema change.
