# Crossed cut · whole-solid FEM comparison

These scripts reproduce [one numerical comparison](../../../docs/results/crossed-localization.md).
They encode the loading and mesh sizing of that experiment only. They are
outside the application and its dependencies. Use Python 3.12 on x86-64
Linux, a persistent work directory and enough memory for a sparse direct
solve. P5, the comparison field, has 995,340 free displacement DOFs.
L6 (1,264,617 free DOFs) used about 15.3 GiB peak resident memory here. Run serially.

## Replay

From the repository root in Bash, use an empty output directory. The
boundary export is only a way to pass the already constructed native
volume to the mesher. No Boolean or solid reconstruction is performed
by the mesher. The input archive includes the original order-12
coefficients so the display application and VTU file are unnecessary.

```bash
set -e
R="$PWD/docs/results/crossed-localization"
S="$PWD/scripts/experiments/crossed_localization"
export A="$HOME/solidcraft-artifacts/crossed-replay"
mkdir -p "$A"
unzip "$R/inputs.zip" -d "$A"
sha256sum "$A"/{feature,job,grid21q12}.json
cargo build --release --locked --offline
target/release/solidcraft-trivariate audit-native-feature "$A/feature.json" "$A/native.step" > "$A/audit.txt"
export PYTHONPATH="$PWD/scripts:$PWD/scripts/experiments"
cd "$A"
uv venv --python /usr/bin/python3 .venv
uv pip install --python .venv/bin/python3 ngsolve==6.2.2608 netgen-mesher==6.2.2608 gmsh==4.15.2 mkl==2026.2.2 numpy==2.5.5 scipy==1.18.1 matplotlib==3.11.2
export PATH="$A/.venv/bin:$PATH" LD_LIBRARY_PATH="$A/.venv/lib:${LD_LIBRARY_PATH:-}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 MKL_THREADING_LAYER=GNU MPLBACKEND=Agg
python3 "$S/curvature.py"
python3 "$S/profiles.py"
while read -r run h remote; do
    python3 "$S/mesh.py" "$run" "$h" "$remote" > "$run.meshlog" 2>&1
    python3 "$S/fem.py" "$run" > "$run.femlog" 2>&1
    python3 "$S/profiles.py" "$run"
done <<'SIZES'
L1 1.30 5.40
L2 0.86 4.70
L3 0.57 4.00
L4 0.38 3.55
L5 0.26 3.25
L6 0.20 3.10
SIZES
for run in P3 P4 P5; do
    python3 "$S/fem.py" "$run" > "$run.femlog" 2>&1
    python3 "$S/profiles.py" "$run"
done
for run in L6 P3 P4 P5; do
    python3 "$S/section.py" "$run"
done
python3 "$S/compare.py"
python3 "$S/figures.py"
```

Compare input digests to the [frozen protocol](../../../docs/results/crossed-localization-protocol.md).
The [follow-up](../../../docs/results/crossed-localization-p-protocol.md)
adds degree only. Check the reported gates independently for each series.
The archived digests describe the run. STEP headers, mesher versions and
roundoff can change output hashes. Repeating L1 from the zip reproduced
the mesh byte for byte and all profile values within 3 × 10⁻¹³ MPa.

## Read the two clocks

Each `.femlog` prints elapsed seconds next to the result dictionary.
This measures mesh reading through equilibrium checks. The earlier
`assembled` timestamp is cumulative. To capture the full command on
Linux, prefix each `fem.py` invocation above with `/usr/bin/time -v`.
Read its elapsed wall time, including field output and volume probes.
Keep `mesh.py` and the separate profile and section passes outside this
timer. For IGA use `free_dofs` and `seconds` from the saved result and
time the complete driver separately. See the [whole-solid comparison](../../../docs/results/adaptive-grid.md#elapsed-time-on-the-whole-solid).

## Numerical checks and retained failures

* The replay reported two native topology edits and the same body digest
  f8ca883ac405f1cf3b1663bc076c211f892f1b7560de09fae6604c0cb6c9d2ec.
  E = 70,000 MPa and ν = 0.33. Clamp all three components at Z = 0.
  Apply −1 MPa in Z on the flat Z = 50 end. Everything else is free.
  NGSolve uses the full domain. No IGA displacement, stiffness or
  internal boundary enters the FEM solve.
* A preliminary default importer mass estimate gave about 167575 mm³.
  Automatic curvature sizing stalled. Direct quadratic elevation gave
  inverted elements. The fixed distance-based sizing rule and HXT
  mesher work on this case. Gmsh warnings describe the initial mesh.
  On each quadratic tetrahedron evaluate the cubic determinant at its
  20 degree-three lattice points and convert to Bernstein coefficients.
  For coefficients below 12% of the positive affine determinant, halve
  the deviation of all six edge midpoints from their chord midpoints.
  Share each change globally and repeat the screen on every affected
  tetrahedron. This moved 97, 120, 127, 81, 95 and 120 edge nodes.
  This floating-point orientation screen supplies no exact CAD certificate
  or local geometric error bound. Only the derived FEM meshes change.
* The integrated volume and loaded area each agree with the native
  reference within 0.003% on all six meshes (limit 0.1%). The resultant
  and reaction agree with the integrated load within 10⁻⁶ relative.
  The free residual is below 5 × 10⁻¹³ on all nine solves (limit 10⁻⁸).
  The initial Python PARDISO wrapper failed at phase 12 with code −1.
  The working route checks matrix symmetry and submits the upper triangle
  of the free system directly to the installed LP64 MKL library.
* Probe coordinates are checked by mapping back to physical space.
  Every fixed profile station resolved within 10⁻⁶ mm. The first
  supplementary P4 raster attempt failed this check. On each P4 cut
  one pixel at (X,Z) = (31.70,30.15) mm had an inversion error
  (0.195 and 0.251 mm). The plot routine masks that pixel in both
  fields and reports it. No samples were lost in the published P5 maps
  or any convergence trace. The raster is for inspection only.
* The point display uses 213,346 VTU locations. Its original maximum was
  read with vtkXMLUnstructuredGridReader from point_von_mises_mpa.
  For the profile and raster comparisons differentiate the saved IGA
  field and the FEM displacement on their respective physical domains.
  The volume search uses NGSolve's degree-two tetrahedron integration
  rule with four interior samples per element. No peak is extrapolated.
