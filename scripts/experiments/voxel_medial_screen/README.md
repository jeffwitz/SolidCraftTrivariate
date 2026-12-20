# Reproduce the voxel screen

[Protocol](../../../docs/results/voxel-medial-screen-protocol.md) · [interpretation](../../../docs/results/voxel-medial-screen.md).
Run from the root of the inventory-based branch. Python 3.12.3, NumPy 2.5.5,
SciPy 1.18.1, Matplotlib 3.11.2. The inventory and native companions are
tracked. No tetrahedral model, stress field, fitted solution or NURBS refit.

```bash
set -eu
R=$PWD
D=$R/scripts/experiments/voxel_medial_screen
C=$R/docs/results/opening-bevel-fit
export PYTHONPATH=$R/scripts/experiments/curved_hex_inventory
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
(cd "$D" && python3 -m unittest -v test_voxel)
A=$(mktemp -d)
cd "$A"
unzip -q "$C/inputs.zip"
head -4 "$C/inputs.sha256" | sha256sum -c -
python3 "$D/run.py" feature
python3 "$D/run.py" before
python3 "$D/review.py"
```

Compare `publication/` to the [tracked results](../../../docs/results/voxel-medial-screen/).
`review.py` checks the matched and unmatched counts against the individual
observations. `STOP` is the recorded scientific verdict, not a script error.
For each grid 0 (coarse), 1 (fine A), 2 (fine B), NPZ arrays `<tag>_targets`
index the zero-based hex ledger, `<tag>_matches` give ten control indices per
target, and `<tag>_union` and `<tag>_sheet` contain distances in mm for every
object. `conflict` indexes links; `singular` and `angle` index cells. For
example `np.count_nonzero(d['conflict_union'][d['conflict_targets']] <= 2)`
reproduces the number of conflicting pairs hit. The full scratch archives
`{feature,before}-{0,1,2}.npz` also contain `points`, `feet` in voxel units
(convert with `origin+h*points`), source `regions` and `labels` for each
pair, and `seam` / `end` masks. No persisted model or meshing format.
