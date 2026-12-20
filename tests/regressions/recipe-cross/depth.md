# Long rear web — exact reproduction of the rejected J3 edit

At `a49e35cc`, run `crossing_readback.py depth` in the environment in
[the report](../../../docs/results/recipe-cross.md). The only edit extends
the blind floor from 15 to 17 mm (one quarter of remaining rear stock).
`complete()` stops in the prefix at `('rim-x', 0, 9, 0)`, before committing
any result. The adjacent web `('rim-x', 0, 10, 0)` fails too. At the proof
budget the first failing leaf has (lower det, upper κ²) ≈
(1.620504, 2716.004519). The closed 7×7×7 diagnostic gives κ₂ up to 50.9191,
not just a loose certificate. The failed assertion for the edited construction
is that each element can return `certify(net)[1] <= 2500`. Both crossing
options share these outer strips; replacing a crossing cell cannot fix this.
The original cycle and raw data are at the immutable revision above. The
repair must use an interval rule, not a local override or larger κ budget.
