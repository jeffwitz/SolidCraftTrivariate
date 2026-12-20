# J2a — metric collar on a spline entrance

[Protocol](recipe-bevel-protocol.md) `30793256` · [builder and readback](../../scripts/experiments/recipe_hex/bevel_readback.py) `6c4a8582` · [results](recipe-bevel.json) · [proof](../capabilities/analysis-bevel.md).

**Pass for the complete local collar, not C5.** The lateral sketch at
D=0.25 mm gives 56 intervals, 112 hexes, 168 exact pairs. No open seam.
Certified κ₂≤14.002 throughout, sampled max 11.507. Wall exact on the
quantized sketch. Offset distance error strictly below 0.488282 µm by
polynomial bounds, largest diagnostic sample 0.030306 µm. Removed wedge
2.795946291 mm³ vs 2.795945843 mm³ parallel-strip check; near-tangent
quantized source joins make the latter a diagnostic, not exact equality.
All eight reserved challenges passed. Also 50 seeded constructions with
motion checks and five atomic refusals. The independent re-evaluator checks
raw nets; it does not derive a separate geometry. The local outer interface
and inner depth are construction choices only. Neither adjacency to the
rest of a stock nor a field was checked here.

```
uv venv --python /usr/bin/python3 --system-site-packages build/hexenv
uv pip install --python build/hexenv/bin/python gmpy2==2.3.2
PYTHONPATH=. OPENBLAS_NUM_THREADS=1 build/hexenv/bin/python scripts/experiments/recipe_hex/bevel_readback.py
```

Python 3.12, NumPy 2.4.4. The replay regenerates the JSON from the input
archive and the reserved ellipselike **polynomial** cubics, not conics.
