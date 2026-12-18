# Complete crossing: two independent fields

[Protocol](../../../docs/results/material-sites-protocol.md). Research scripts,
not product operators or new document formats. Use the same environment and
native executables as the [opening-bevel replay](../opening_bevel/README.md).
Additional build inputs: a C++17 compiler with OpenMP and system Eigen headers.
`shape.so` is loaded from the working directory: build and run only in a clean
private directory. The fitted run does not depend on Eigen or on MLS.

From the opening-bevel instructions, use the exports (including MKLROOT), build
the locked Rust executables, extract inputs and run the native audit in `$A`.
Generate `fitted.json` via the same certified polynomial command (only the
geometry metadata and **not** the displacement will be carried over). No new
FEM run is needed. The Python paths must include `opening_bevel` and the
experiment modules. With `$R` pointing at this checkout:

```bash
set -eu
export E=$R/scripts/experiments/material_sites
export PYTHONPATH=$D:$E:$PYTHONPATH
cd "$A"
python3 - <<'PY'
import json,subprocess
from run import KERNEL,inputs
body,job=inputs()
raw=subprocess.check_output([KERNEL,'feature.json',str(job['plan']['max_cells'])])
json.dump([json.loads(t) for t in raw.splitlines()],open('cells.json','w'))
PY
mkdir chord fine
ln -s ../job.json chord/
python3 "$E/prepare_chord.py"
lib=$R/target/release/deps
# Use the unique archive produced by this revision in a clean target directory.
rustc --edition 2021 -O -L dependency=$lib --extern solidcraft_trivariate=$(ls "$lib"/libsolidcraft_trivariate-*.rlib) "$E/chord.rs" -o chord/chord
(cd chord && ./chord > feature.json)
python3 "$E/verify_faces.py"
for q in 6 8; do
  python3 -u "$R/scripts/experiments/affine_space.py" chord "$q" --smooth --rails --matched
done
bash "$E/build.sh"
python3 "$E/test_sites.py"
python3 "$E/test_replay.py"
python3 "$E/sites.py"
python3 "$E/material_solve.py"
(cd fine && ln -s ../{feature.json,job.json,cells.json,audit.json,shape.so} . && python3 "$E/sites.py" --fine && python3 "$E/material_solve.py")
python3 "$E/check_chord.py"
python3 "$E/verify.py"
(cd fine && python3 "$E/verify.py")
MPLBACKEND=Agg python3 "$E/plot_trial.py" .
```

Keep the pilot and fine working directories separate. `chord/feature.json`
is an **analysis-only body wrapper**, not a new SolidCraft companion. It has
no feature history or digest; do not install it as a native revision. Exact
face checks are performed in Rust before the independent SciPy readback.
The output directories each have a `metrics.json` and a `stresses.npz` with
all raw tensors, keyed by order. No force data is read from the reference.
The archived tensors and `xyz` are read only for assessment. `plot_trial.py`
also accepts a directory containing just the three output tensor archives.

For independent re-scoring of the archived measurements, run
`python3 "$E/readback_trial.py"` (NumPy only). It checks all 24 profile
gates from principal-stress differences. This does not re-solve the systems.

## What MLS means here

Moving least squares (MLS) is the family of local polynomial fits, not a
particular implementation of Hermite surface reconstruction. Background:
[Lancaster and Salkauskas (1981)](https://doi.org/10.1090/S0025-5718-1981-0616367-1),
[diffuse elements, Nayroles, Touzot and Villon (1992)](https://doi.org/10.1007/BF00364252)
and [element-free Galerkin, Belytschko, Lu and Gu (1994)](https://doi.org/10.1002/nme.1620370205).
[Rassineux, Villon, Savignat and Stab (2000)](https://doi.org/10.1002/1097-0207%2820000910%2F20%2949%3A1%2F2%3C31%3A%3AAID-NME921%3E3.0.CO%3B2-6)
use local Hermite diffuse interpolation for **surface remeshing**. Here the
surface is given. The field being approximated is the volume displacement,
with no prescribed Hermite normal data. The implementation differentiates
the moment system and weights, not just the local polynomial. Site amplitudes
are unknown coefficients, generally not displacement samples. These sites
are not particles of a material point method (MPM).
