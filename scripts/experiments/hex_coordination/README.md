# H0 experiment replay

[Protocol](../../../docs/results/hex-coordination-protocol.md) · [report](../../../docs/results/hex-coordination.md).
Run the [inventory](../curved_hex_inventory/README.md) setup for both native
companions first. Keep its temporary directory `A` including the two fresh
TSVs and checked JSON inputs. Use the same environment (SciPy 1.18.1 with
bundled HiGHS). From root:

```bash
R=$PWD
D=$R/scripts/experiments/hex_coordination
export PYTHONPATH=$R/scripts:$R/scripts/experiments/curved_hex_inventory${PYTHONPATH:+:$PYTHONPATH}
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
(cd "$D" && python3 -m unittest -v test_assign)
cd "$A"
for name in feature before; do
  python3 "$D/prepare.py" "$name"
  python3 "$D/experiment.py" "$name"
  for opt in free 125 200; do
    python3 "$D/experiment.py" "$name" threshold "$opt"
  done
done
python3 "$D/verify.py" feature before
python3 "$D/draw.py"
```

The archived threshold trials were run concurrently on separate inputs, with
the inventory root pointed to the same tracked ledgers. Replaying a timeout
need not return identical assignments. Each solver stage has its own wall
clock. `verify.py` can also read the published JSONs copied into `A` after
regenerating menus. Names without a budget suffix are the original column
formulation; suffixed ones are the retry. Line indices in `conflicts` and
`excluded` refer to the [inventory links](../../../docs/results/curved-hex-inventory/).
Sheet `axes` encode `3*cell + local axis`. Use the recorded `plan` (keyed by
zero-based cell number), not the solver's slack, to count mismatches. Output
is a discrete proposal on a subset only, **not** a new body or solver input.
