# C5: two intersecting spline removals, mitered stock round and entrance bevel

Claim, offline only. [J3 protocol](recipe-cross-protocol.md) `54f1bef2`;
locked implementation `a49e35cc`. **Named geometry passes, rotated half-size
passes, depth hold-out fails.** This is not a class-wide pass. No field or
host qualification. See [measurements](recipe-cross/report.json), [transformed
control](recipe-cross/motion.json), [refusal](../../tests/regressions/recipe-cross/depth.md).

## What the first test establishes

Use only `feature.json` from the pinned archive: four stock lines, two cycles
of three polynomial cubics, operation identities, planes and dimensions.
Local frame in mm: 80.5 × 48 × 50, Z through; lateral starts at y=−25,
ends at y=15. R=2 around the upper perimeter, D=0.25 equal bevel on the
lateral opening only. The prefix already contains **both** cuts and R2.
The bevel is withheld, not the thin integration layer. Neither the old
990-cell partition nor a fitted shell, STEP, or THB grid is an input.

| Direct | Prefix | With bevel |
|---|---:|---:|
| Real hexes / internal face pairs | 6166 / 17188 | 6166 / 17188 |
| Proof leaves (not new cells) | 6587 | 6601 |
| Lower bound det J (mm³; rounded down) | 0.0231825 | 0.0231825 |
| Upper bound κ₂ (rounded up) | 49.98847 | 49.98847 |
| Sampled κ₂ max / scaled J min | 45.5927 / 0.25049 | 45.5927 / 0.25049 |
| Outer arc faces / entrance bevel faces | 144 / 0 | 144 / 34 |
| Intersection of the two walls | one loop, 48 edges | one loop, 48 edges |
| Blind floor area (mm²) | 343.689256713 | 343.689256713 |
| Numerical volume (mm³) | 166928.941496448 | 166926.145550559 |
| Independent design volume (mm³) | 166928.941039879 | 166926.145093981 |

The wedge is 2.795945889 vs 2.795945898 mm³. Reference: analytic mitered
blank, Green area of the cubics, overlap integral of the product of the
original widths by independent polynomial inversion (2646.704170076 mm³),
and the parallel-strip check `perimeter D²/2 + π D³/3`. The latter is a
numerical veto, not an exact corner model. Quadrature of the delivered nets
integrates the polynomial determinant with sufficient Gauss order; rational
rim uses order 16. All these checks use floating point, **not** domain proofs.
The reference is the quantized recipe, not the earlier independently fitted
body or the SolidCore replay. Do not mix their volume baselines.

The alternative contains 6172 hexes and 17206 pairs. On both states the
first eligible turn cell meeting **both** walls and passing the stricter
parent proof is replaced by a concentric one-third cube and six frusta.
Each outer trace is the complete parent trace. The six frusta cover by
largest absolute centered coordinate, tie faces included. Their local
Jacobian, up to orthogonal transformations, has two tangential scales L in
[1/3,1], axial D'=1/3 and two shears at most D'. Thus det≥1/27 and the
squared Frobenius product ≤(3+2q)(1+4/q) ≤91/3 for q=(L/D')² in [1,9].
Composition gives det>0.04382 and κ₂<48.486 on all seven children. There
are 18 new interior faces. The alternative is represented **in factors**
(`shell.py`, parent key in each report), not a second dense copy. This
changes connectivity but shares the sweep geometry and cannot rescue a
singular parent or a remote rim. Direct wins by six elements. This is not
an independent second algorithm for fitting the intersection.

The named half-scale replay permuted coordinates (z,x,y) and shifted by
(11,−17,3); every local net checked under this frame and scaling; IDs and
connectivity unchanged. Both states took 108 s combined on this run, peak
RSS 127648 KiB (`/usr/bin/time -v`, not a performance comparison). The
**other** reserved input extended depth from 40 to 42 mm. A shared outer
rim strip failed the same κ bound in the prefix; it would be wrong to
claim this as a pass or to continue to the bevel on that model.

## Reproduction

Use Python 3.12 with numpy, scipy and gmpy2. From the repository root at
the executable freeze above (without `-O`):

```sh
export PYTHONPATH="$PWD:$PWD/scripts/experiments/recipe_hex" OPENBLAS_NUM_THREADS=1
python scripts/experiments/recipe_hex/crossing_readback.py named
python scripts/experiments/recipe_hex/crossing_readback.py motion
python scripts/experiments/recipe_hex/crossing_readback.py depth  # expected refusal on a49e35cc
```

[Prefix nets](recipe-cross/before.jsonl.gz) · [finished nets](recipe-cross/after.jsonl.gz).
Gzipped diagnostic JSON lines, not a kernel schema. Each row has a cell key,
degrees p,q,r, `(p+1)(q+1)(r+1)` exact XYZW strings in C order (r index
fastest), its boundary tags on [axis,low/high], provenance, determinant and
squared condition witnesses and leaf count. Only traces normalized by axis
swaps, flips and exact degree elevation compare equal. Hashes refer to the
**uncompressed** stream. The before/after arrays differ locally at the
entrance; 84 cells reach degree (24,8,2). These are not 27-node Q2 elements.
