# Offset bands with truncated transverse refinement, homogeneous crossing

[Primary freeze](../../../docs/results/offset-thb-dirichlet-protocol.md) ·
[Depth addendum](../../../docs/results/offset-thb-depth-protocol.md) ·
[Results](../../../docs/results/offset-thb-dirichlet.md). Research scripts
only. From the repository root in the [Dirichlet environment](../dirichlet_crossing/README.md)
with LP64 MKL. The reference mesh is not needed to replay: the matched FEM
platen tensors, probe coordinates and design history are already tracked.

```bash
set -eu
R=$PWD E=$PWD/scripts/experiments
H=$E/offset_thb
export PYTHONPATH=$E/dirichlet_crossing:$E/sketch_offset_crossing:$E/sketch_offset_space:$E/opening_bevel:$E:$R/scripts:$R/tests/references:$E/crossed_localization
export SCT_THB_DIRECT=mkl MKL_THREADING_LAYER=GNU MPLBACKEND=Agg
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
ruff check "$H"
cd "$(mktemp -d)"
python3 "$H/forms.py" 6 9
python3 "$H/couple.py" 6 9
for q in 6 9; do
  MKL_NUM_THREADS=3 OMP_NUM_THREADS=3 python3 "$H/solve.py" "$q"
  python3 "$H/assess.py" bulk{1,2,3}q$q offset{1,2,3}q$q
done
mkdir depth
(
  cd depth
  python3 "$H/depth.py"
  for q in 6 9; do
    MKL_NUM_THREADS=3 OMP_NUM_THREADS=3 python3 "$H/extended.py" "$q"
    python3 "$H/assess.py" bulkYq$q offsetYq$q
  done
)
python3 "$H/summary.py"
python3 "$H/test_ladder.py" -v
python3 "$H/plot.py"
```

The solve drivers read no probe coordinates. The finest moment matrix is
restricted to both coarser spaces by congruence before weak-row screening.
`depth` reads only the L2 q6 bare vector plus design data and material.
`assess` reads every vector in XZ-plane, Y, component order followed by the
original band ordering. `test_ladder` and `plot` also run directly in the
archived results directory. The raw archive omits prior-run duplicates;
`Uref` is from `dirichlet-crossing`, not the P5 pressure tensor.
