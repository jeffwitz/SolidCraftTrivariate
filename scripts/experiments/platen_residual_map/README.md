# Mixed-boundary residual probes on the native crossing

[Freeze](../../../docs/results/platen-residual-map-protocol.md) ·
[Results](../../../docs/results/platen-residual-map.md). Experimental,
one pinned U replay. Start from the [native replay](../native_offset_thb/README.md)
environment with its saved `bulkYq{6,9}.npy`, `offsetYq{6,9}.npy`, audit
and feature files in `$BASE`; save the matching `cartYq{6,9}.npy` from the
[Cartesian replay](../cartesian_band_control/README.md) in `$CART`. These
are **solution coefficients**, not the postprocessed station tensors. Use
Bash, the same Python environment, release executable and single-thread
settings as the native assembly. From the repository root:

```bash
set -eu
R=$PWD E=$PWD/scripts/experiments
P=$E/platen_residual_map
export PYTHONPATH=$P:$E/cartesian_band_control:$E/native_offset_thb:$E/offset_thb:$E/dirichlet_crossing:$E/sketch_offset_crossing:$E/sketch_offset_space:$E/opening_bevel:$E:$R/scripts:$R/tests/references:$E/crossed_localization
export MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$(mktemp -d)"
ln -s "$BASE"/{feature.json,audit.json,native.step,bulkYq{6,9}.npy,offsetYq{6,9}.npy} "$CART"/cartYq{6,9}.npy .
python3 "$P/global_work.py" 9 6
python3 "$P/local_work.py" 9 6
python3 "$P/direct_check.py" 9 6
python3 "$P/maps.py"
python3 "$P/figure.py"
python3 "$P/restricted.py"
python3 "$P/diagnose.py"
python3 "$P/test_map.py" -v
```

`maps.npz` contains component-wise scores (not stresses) on x,y,z Greville
coordinates in mm in the design frame; add the design origin for world
coordinates. Axes are X,Y,Z,displacement component. A zero can also mean a
constrained or screened test. To read back the archive only, run `figure.py`
and `test_map.py Map.test_readback` from the directory with `metrics.json`
and `maps.npz`. The second experiment's check flags are **false** even when
the test suite succeeds. `diagnose.py` keeps its q6 counterexample.
