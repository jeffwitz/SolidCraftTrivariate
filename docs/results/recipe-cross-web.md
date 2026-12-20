# C5: common web spacing, matched replays and delivered volume

Claim J3-R. [Original failure](recipe-cross.md) at 42 mm **stands**.
[Repair freeze](recipe-cross-web-protocol.md) `2f13bb86`, executable
`c52e2f7b`, additional stream checks `0136daac`. **Pass for the five
specified replays** (both stages and the two local topologies). Not a
production mesher or a claim on general pairs of sweeps. No mechanics in J3.

![Complete volume and exposed cut walls](recipe-cross-web/crossing.png)

[Finished exact nets](recipe-cross-web/after.jsonl.gz) · [nominal report](recipe-cross-web/report.json) · [all controls and adjacency hashes](recipe-cross-web/controls.json).
Units mm. Each of the two removals is a single-lobed cycle of three source
cubics. The four turn boxes are disjoint in the common projection; the floor
is beyond the through opening, both are clear of the upper rim. The entrance
bevel fits inside the front web. The constructions and checks rely on these
facts; the recipe reader is not a general classifier of operation history.

## What changed

Where a graph is regular use common projected intervals, a wall strip and
ruled lanes towards the stock, bottom and ceiling. At a reversal use a fan of
quads in that opening's sketch plane. Lift through the **other** opening's
regular graph, instead of collapsing the tangent lane. A plug exists only
behind the blind floor. The front layer carries the displaced entrance rim,
not the crossing. The top strip uses the separate quarter-disc construction
through the miters. A common high-side lane count now comes from clearance,
round radius and bevel depth, not the old fixed count. It costs **408** more
cells along the web. It is not a local refinement transition.

| Depth | Finished volume mm³ | Certified upper κ₂ (rounded up) | Status |
|---|---:|---:|---|
| 40 |166926.145551|49.98847|named|
| 20 |20865.768194|49.98847|half-scale, rotated/translated|
| 42 |166238.767037|49.97388|exposed regression|
| 39 |167269.834807|49.97388|reserved|
| 43 |165895.077780|49.97388|reserved|

Direct: 6,574 hexes, 18,354 interior pairs, 7,992 vertices, same ordered
vertex incidence, degrees and external tags **per stage** through all edits.
The alternative from [J3](recipe-cross.md) adds six hexes and 18 pairs;
its local κ₂ bound is <48.486. It changes the intersection connectivity,
not the exterior fit. The smaller direct complex wins. For the named final
net: 7,003 proof leaves, det J ≥0.0231825 mm³ on the closed cubes;
sampled max κ₂ 45.593, minimum scaled determinant 0.25049 (diagnostics).
148 round faces, 64 floor faces, 396 through and 378 lateral wall faces,
34 bevel faces. One 48-edge intersection loop. Volume deviation from
independently inverted cubics <0.00046 mm³ in all ten states. Named
blind floor 343.689256713 mm²; bevel removes 2.795945889 mm³, checked
separately against 2.795945898. No exact equality of floating integrals.

## Geometry argument and scope

* On each restriction use ε=min(0.0002 mm, D/1024). A monotone cubic
  abscissa (only the two endpoints may move by ≤ε/16) re-clocks the graph;
  the composed ordinate differs by <ε by Bernstein inequalities. A turn
  keeps the original parameter, with the same component budgets. The two
  complete source clocks cover each entity without gaps. The normal-offset
  polynomial is compared directly to the **original** tangent on both sides
  of every join. The ruled bevel interpolates between these two contours;
  even adding the offset error costs <(√(1+1/256)+1)ε, below APPROX. This
  concerns equal setback on the quantized curves, not a STEP trimming rule.
* At the intersection the non-affine abscissa ranges of opposite profiles
  are separated by >4ε (nominal minimum 2.31897 mm). Match by the parameter
  of the turn, or either parameter away from turns. Transfer its x change
  to the other, regular graph. There, both source and emitted graph slopes
  have magnitude <8, including piecewise through a join. Even allowing
  **two** endpoint shifts costs at most ε+8·2ε/16=2ε in its ordinate.
  The Euclidean budget is at most √(1/256+1+4)ε <1 µm, in both directions;
  never invert a turn at fixed x. The projected ranges are nested at the
  ends on these inputs. The same wall estimates extend along the straight
  generators; the cuts stay clear of all four exact cylinders.
* The exact trace audit cancels every interior face in opposite orientation
  and pairs every exterior edge. All open wall faces, including interiors of
  lifted fans, are checked against the complete recovered rim curves by
  coefficient identities. Each cycle has strict angular progression about
  an interior point and winding one. The two x turns split each cycle into
  ordered branches. Hence the through and lateral extrusions meet only on
  the common branches, with the single recorded loop and no hidden cap.
  For each regular x, remove the through strip, then the lateral strip up to
  its floor; keep their overlap removed **once**. The plug fills the remaining
  strip behind the floor. At turns the fan replaces that planar subdivision
  with the same boundary. The bevel loops stay nested by the cross-product
  tests; the rectangular perimeter terminates on the common miter planes.
  These are the boundary of the constructed material with unit outward
  orientation. By degree, positive local signs give one preimage inside,
  none outside, with common traces identified. This uses the construction
  and its ordering, **not** a generic inference from positive determinants,
  watertightness or the volume diagnostic alone. Map regularity is proved
  on the delivered nets; field admissibility is a separate question.

Reproduce with J3's environment and assertions enabled:

```sh
export PYTHONPATH="$PWD:$PWD/scripts/experiments/recipe_hex" OPENBLAS_NUM_THREADS=1
for c in named motion depth shorter longer; do
  python scripts/experiments/recipe_hex/crossing_readback.py "$c"
  python scripts/experiments/recipe_hex/cross_archive.py "build/recipe-cross-web/$c" "$c"
done
python scripts/experiments/recipe_hex/cross_vetoes.py -v
```

Stream checks replay every certificate, compare oriented homogeneous nets
at common degrees, check full wall lifts and compare hashes on uncompressed
lines. Four negative controls include a face-interior corruption and a
missing hex. Nominal two-state generation took 89 s (126508 KiB peak on this
run); no speed ranking. No claim for arbitrary parameter changes, protected
material interfaces, analysis bases, exports, or high-order solver readiness.
