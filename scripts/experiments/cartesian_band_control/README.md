# Matched Cartesian carriers on native U

[Protocol](../../../docs/results/cartesian-band-control-protocol.md) ·
[Report](../../../docs/results/cartesian-band-control.md). Research only.
Use the [native replay environment](../native_offset_thb/README.md). From
its Bash session after setting `R`, `E`, `N`, `PYTHONPATH`, MKL and thread
variables and building the release executable, **in a new directory**:

```bash
set -eu
C=$E/cartesian_band_control
cd "$(mktemp -d)"
unzip -p "$R/docs/results/opening-bevel-fit/inputs.zip" feature.json > feature.json
"$R/target/release/solidcraft-trivariate" audit-native-feature feature.json native.step > audit.json
for q in 6 9; do
  python3 "$N/native_run.py" assemble "$q"
  python3 "$C/trial.py" build "$q"
  MKL_NUM_THREADS=3 OMP_NUM_THREADS=3 python3 "$C/trial.py" solve "$q"
done
python3 "$C/band_verdict.py"
python3 "$C/figure.py"
python3 "$C/test_carriers.py" -v
```

As in the recorded run, the native replay's `feature.json`, `audit.json`,
`native.step`, `K{6,9}.npz`, `top{6,9}.npy` can instead be linked into the
new directory to skip extraction, audit and bulk assembly. Do not link B or
C: those file names are reused for the new blocks. No new mesh required.
The archived comparisons and FEM come from the repository. `cartesian.npz`
contains the two additional raw stress fields in the same order as the native
archive. To check all six fields without solving, run `test_carriers.py -v`
from `docs/results/cartesian-band-control` with the above environment.
