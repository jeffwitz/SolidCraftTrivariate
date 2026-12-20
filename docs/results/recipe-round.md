# J2c — stock with four mitered cylinders

[Freeze](recipe-round-protocol.md) `d0fa088f` · [contract and proof](../capabilities/analysis-round.md) · [all readbacks](recipe-round.json).

Pass in isolation. On C4: 146 hexes, 384 internal pairs, 28 cylindrical
faces, κ₂≤27.047, sampled 9.392 or less. On the original stock without
any removal: 4754 hexes, 13546 exact internal pairs, 124 cylindrical
faces, κ₂≤25.840 throughout vs sampled maximum 9.968. Integrated volume
192982.457162846 vs 192982.457162848 mm³ analytically. Eight reserved cases
pass. Each check includes a replay, doubled size with a moved frame,
positive weights, Jacobian/condition probes, exact cylinder identities and
both contact lines. Additionally 50 seeded constructions and transformed
copies and seven near misses. No analysis admissibility claim.

The initial readback (`a7f9dbe1`) incorrectly labelled the inner vertical
radius as top. C4 cells 38 and 53 share that face in opposite orientations
at y=5, z=9..10. [Regression](../../tests/regressions/round_inner_spoke.py),
corrected in `4ffe7652`. On the second run the source parser compared
(90,−50,2) against (45,−25,1) literally and stopped before the second
solid. `9aa45191` compares source coordinates by exact cross products.
The delivered homogeneous nets still must match literally. Both are
oracle defects; the builder, cases and acceptance tests were not relaxed.

```
cargo build --locked --offline --release --example recipe_round
cargo test --locked --offline --release --test analysis_round
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 scripts/experiments/recipe_hex/stock_round.py
PYTHONPATH=scripts/experiments/recipe_hex /usr/bin/python3 tests/regressions/round_inner_spoke.py
```
