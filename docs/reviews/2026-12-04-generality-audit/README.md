# External generality audit, 2026-12-04

Kind: review record (not a contract, not a claim report).

Reviewed revisions: `main` at `1b1c5f9` and `claude/edge-generality-sweep`
at `bad7788`. The audit text (`audit.md`) is kept in its original French.
The witnesses are standalone exact scripts (Python standard library,
`fractions` only); they are review evidence, not production code.

| File | Content |
|---|---|
| `audit.md` | Diagnosis and proposed plan |
| `collar_counterexample_math.md` | Seven-cell collar for the fan of `nearly_flat_corner_cell_refuses`, with the 28 factored corner determinants |
| `collar_counterexample.py` | Exact check of that collar; writes `collar_counterexample.json` (ignored by Git) |
| `verify_corner_map.py` | Exact checks of the regular 2×2 corner map and its inverse |
| `plot_collar.py` | Optional figure (Matplotlib); writes `collar_counterexample.png` (ignored) |

Reproduce:

```sh
python3 -I docs/reviews/2026-12-04-generality-audit/collar_counterexample.py
python3 -I docs/reviews/2026-12-04-generality-audit/verify_corner_map.py
```

Both were rerun on 2026-12-04 and pass; the regenerated JSON was identical
to the one supplied with the audit.

How the findings were taken into account: see
[the resumption guide](../../plans/2026-12-04-hard-problems-handoff.md).
