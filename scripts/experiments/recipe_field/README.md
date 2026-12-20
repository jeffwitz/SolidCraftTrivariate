# C5-P fitted THB offline replay

For **new calculations from an edited revision**, use the
[linked fitted study](../../../docs/capabilities/linked-thb.md) instead.
The commands below for the frozen reference do not read a live CAD document.

[Scope and interpretation](../../../docs/results/recipe-field.md) ·
[locked protocol](../../../docs/results/recipe-field-protocol.md). No desktop,
STEP or native solver invocation. The immutable input is the audited **after**
stream, not a regeneration from a screenshot or from the FEM. Recheck J3-R
first for an untrusted file: `space.load()` requires the archived digest and
uses exact corner incidence **after** the full homogeneous face audit.

Python 3.12.3, NumPy 2.4.4, SciPy 1.17.1, Matplotlib 3.10.9 (plots),
MKL 2026.2.2 LP64 PARDISO (`libmkl_rt.so.3`, not redistributed). Use a
64-bit Linux shell with assertions enabled and a fresh output directory.
Set `MKLROOT` to the installed prefix containing `lib/`. From the repository:

```bash
set -eu
export D=$PWD/scripts/experiments/recipe_field R=$PWD/docs/results/recipe-field
export PYTHONPATH=$PWD:$PWD/scripts/experiments/recipe_hex:$PWD/scripts/experiments:$D
export LD_LIBRARY_PATH=$MKLROOT/lib:${LD_LIBRARY_PATH:-}
export MKL_THREADING_LAYER=GNU OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1
python -m unittest -v test_field test_transfer
# Quick archived tensor check and profile graphic, no factorization:
python "$D/plot.py" "$R"
export A=$PWD/build/c5-field-replay
mkdir -p "$A"
cp "$R/solidcore.json" "$A/"
python "$D/elastic.py" 0 4 "$A"
python "$D/elastic.py" 1 4 "$A"
python "$D/jumps.py" "$A" L0q4 L1q4
python "$D/elastic.py" 0 6 "$A"
for q in 4 6; do python "$D/elastic.py" 2 "$q" "$A"; done
python "$D/jumps.py" "$A" L0q6 L2q4 L2q6
python "$D/nesting.py" "$A"
python "$D/readout.py" "$A" L0q4 L1q4 L0q6 L2q4 L2q6
python "$D/compare.py" "$A"
python "$D/plot.py" "$A"
```

Never derive L2 from a different indicator. `jumps.py` creates that input
only for `L1q4`. Compare `metrics.json` including both *failed* benchmark
conditions, not byte identity of timers, PARDISO roundoff or sign of a tie.
`nesting.py` checks the levels against the archived selection and replays
the worst jump; it does not use any FEM result. `compare.py` checks the
source hashes, stress invariants using principal values, and both
quadratures. Read the verdict fields; successful execution is **not** a
scientific pass. `L2q6.npz` stores the actual final coefficient array `u`
and one integer level per input hex, usable with `jumps.recover(load(), path)`.
The tensor index order is `[line A/B, offset 0.5/1 mm, station, i, j]`.
Raw FEM positions and tensor references live in `opening-bevel-fit/stresses.npz`.

## Additional face-graded level T (Gauss 4 and 6)

[Protocol](../../../docs/results/recipe-turn-thb-protocol.md). Keep the same
Python setup as above. The first run's exposed A/B lines cannot be used
for marking. This experiment takes the exact archived L2 levels. Neither
new FEM data nor the control solutions enter `graded.py`:
the same pressure law and isotropic constants are used by `elastic.py`.
The two archives of **stresses**, the plan and all scoring inputs are in
the checkout, so no access to the original FEM solver is needed to audit
the score. `--verify` uses the recorded numerical environment (including
NumPy and SciPy versions above); it compares the score structure exactly.

```bash
export T=$PWD/docs/results/recipe-turn-thb
python -m unittest -v test_field test_transfer test_graded test_turn_score
python "$D/turn_score.py" "$T" --verify
# Optional plots. The wall rendering uses VTK 9.1, Pillow, a usable OpenGL
# display and DejaVu Sans. No display is needed for either mechanical solve.
python "$D/turn_plot.py" "$T"
python "$D/turn_view.py" "$T"
```

Full recomputation (fresh directory, monitor peak RSS and abort at 15 GiB per
process; one solve at a time). The q4 process writes the plan; q6 must obtain
the same plan, and the audit also compares it to the archived mask. `jumps`
uses both sides of all original macro faces, with 3×3 Gauss per finest tile.

```bash
export B=$PWD/build/c5-turn-replay
mkdir "$B"
for q in 4 6; do python "$D/graded.py" "$B" "$q"; done
python "$D/jumps.py" "$B" Tq4 Tq6
cp "$T"/control.{json,npz} "$B"/
python "$D/turn_audit.py" "$B" Tq4 Tq6
python "$D/turn_score.py" "$B"
python "$D/turn_plot.py" "$B"
python "$D/turn_view.py" "$B"
```

For **independent reference regeneration**, substitute the following for
the `cp` line. It needs the external `opening-fit` directory (`P4.npy`,
`P5.npy`, `L4.msh`, `L5.msh`, `probes.npz`, `q8.json`) and `solidcore-replay`
(`0.001.sol`, `stresses.npz` from the direct 1 µm arm). Point `FIT`, `HOST`
and `NGPY` at those directories and the NGSolve 6.2.2608 Python interpreter
(NumPy 2.5.5) respectively. These original solver dumps are not part of this
checkout. The reader verifies their digests, including the original probe
positions needed to restore the enriched FEM space. It checks all four
original fields **before** evaluating the reserved ones. It does not
interpolate any tensor or solve a different FEM problem.

```bash
PYTHONPATH=$PYTHONPATH:$PWD/scripts:$PWD/tests/references:$PWD/scripts/experiments/crossed_localization \
  "$NGPY" "$D/reserve.py" "$B" "$FIT" "$HOST"
```

`control.npz` contains `xyz`, `P4`, `P5`, `q8`, `host` on C and D only.
`stresses.npz` contains `L2q6`, `Tq4`, `Tq6`, in A/B/C/D order. Axis 1 is
0.5/1 mm for A/B, 0.5/0.75 mm for C/D. Remaining axes are station, i, j.
`Tq6.npz` holds the final displacement coefficients and all local levels.
`turn_plot.py` also writes the descriptive, post-hoc two-end split on D;
it never selects or changes a station in the scoring code. Changing FEM
resolution, ROI, quadrature or topology requires a new protocol.

## Strong displacement controls on the fitted C5 mesh

[Protocol](../../../docs/results/recipe-dirichlet-protocol.md) ·
[Results](../../../docs/results/recipe-dirichlet.md). Use the same `D`,
`PYTHONPATH`, MKL LP64 setup and single BLAS thread as for pressure above.
No solver or host change. Run the jobs **serially** (about 10 GiB each for
L3). NGSolve is not needed to read the independent U FEM archive.

```bash
python -m unittest -v test_field test_transfer test_graded test_turn_score test_imposed test_travel_score
export U=$PWD/docs/results/recipe-dirichlet
# Reconstruct the U traces and recover the physical stress tensors at 8,896
# locations from the two archived displacement vectors, without re-solving:
python "$D/travel_score.py" "$U" --verify
# New solves, in a different directory:
export A=$PWD/build/c5-travel-replay
mkdir -p "$A"
python "$D/travel.py" U4 "$A"   # full L3 q4; re-factor P4 on the identical adapted basis
python "$D/travel.py" U6 "$A"   # full L3 q6
python "$D/travel.py" local "$A"  # held-out L0 q4 subset
python "$D/travel_score.py" "$A"
python "$D/travel_audit.py" "$A"
```

`travel.py` calls `assemble` for the elastic operator and its pressure load,
**discards that load** for each U and local solve and applies the prescribed
trace by lifting. Only the separate `P4` cross-check uses the pressure RHS.
This `P4` means *fitted pressure at quadrature order four*, not the historical
coarse tetrahedral mesh. The `faces` entries store `(macro,axis,end)`.
The full mask uses all faces tagged `top`. The subset accepts only complete
faces whose control hull is in the left half, in the local sketch frame.
`imposed.adapted` returns a mesh view with a new vertex stencil. Use this same
view for all field evaluations; `jumps.recover(load(), ...)` would silently
use the **wrong** stencil. The normals to these faces are parallel to +z.
Tangential displacement is free. The platen is bilateral, not contact.

Each NPZ contains full displacement components, levels and selected faces.
`metrics.json` compares against `Uref` only; read the separate gates even if
the program exits successfully. `travel_audit.py` adds diagnostic trace rank,
order-eight top readback and rescaling of the U field to the fitted pressure
mean. `audit.json` uses a centered second pass for standard deviations; the
one-pass `stdev` of a constant trace in solve logs suffers cancellation.
Trace acceptance uses errors about the **prescribed** constant directly.
The main `--verify` replays the numerical environment quoted above; timings
and memory are not compared across fresh executions.

## Curved triangles before smoothing: C5 experiment only

[Primary freeze](../../../docs/results/mixed-bezier-protocol.md) ·
[reference supplement](../../../docs/results/mixed-bezier-rim-protocol.md) ·
[trace control](../../../docs/results/mixed-bezier-trace-protocol.md) ·
[readback](../../../docs/results/mixed-bezier.md). No manuscript dependency.
Use the environment at the top of this file, from the repository root.
`C` is the published directory. Never point `A` at an existing assembly:
`data.npy`/`index.npy`/`load.npy` are **not** interchangeable between R and W/M.
No external solver dumps or FEM interpreter are needed to check the table.

```bash
export C=$PWD/docs/results/mixed-bezier
python -m unittest -v test_field test_transfer test_graded test_imposed test_turn_score test_travel_score test_rim
python "$D/rim_score.py" "$C" --check
export A=$PWD/build/mixed-replay
mkdir -p "$A/r"
python "$D/rim_geometry.py" "$A"
python "$D/rim_probes.py" "$A"               # independent H, physical positions
cp "$C"/{fem.json,fem.npz,G[01].json,G[01][PU].npz} "$A/"
python "$D/rim_assembly.py" "$A"
for q in 9 6; do for space in W M; do python "$D/rim_solve.py" "$A" "$space" "$q"; done; done
python "$D/rim_probes.py" "$A" {W,M}{P,U}{6,9}
python "$D/rim_jumps.py" "$A"
cp "$A/sites.npz" "$A/r/"
python "$D/rim_assembly.py" "$A/r" R
for q in 9 6; do python "$D/rim_solve.py" "$A/r" R "$q"; done
python "$D/rim_probes.py" "$A/r" R{P,U}{6,9}
python "$D/rim_split_audit.py" "$A/r"
cp "$A/r/"{R[PU][69]*,split-jumps.json} "$A/"
python "$D/rim_score.py" "$A"
python "$D/rim_plot.py" "$A"
```

To re-evaluate the **archived displacements** without a new factorization,
copy `$C/{W,M,R}{P,U}{6,9}.npz` into `$A/` in place of the two assemblies
and three families of solves. R also needs its four displacement files in
`$A/r/` before the `rim_probes.py` call. Scores are in fractions, not percent.
Numerical timings, RSS, mesh digests and low bits may vary across machines.
`--check` is for the original tensors on the documented NumPy stack.

For *independent reference regeneration* set `FIT` and `NGPY` as for the
turn study. `FIT` also needs the SHA-locked `native.step`. `UL4` and `UL5`
point at `cartesian-band-control/mesh4` and `dirichlet-crossing` respectively,
containing the two `platen-fem.npy` files. These external displacement dumps
are not shipped; all readback tensors are. NGSolve 6.2.2608, Gmsh 4.15.2.
The G controls are whole-body solves, **not** solutions on the near subset.

```bash
export PYTHONPATH=$PWD/scripts/experiments/crossed_localization:$PYTHONPATH:$PWD/scripts:$PWD/tests/references
"$NGPY" "$D/rim_fem.py" "$A" "$FIT" "$UL4" "$UL5"
for i in F0 F1 G0 G1; do
  "$NGPY" "$D/rim_control.py" "$A" "$i" "$FIT/native.step"
done
# Expect a domain refusal, not a solution, for each of the first two:
for i in F0 F1; do
  if "$NGPY" "$D/rim_control.py" "$A" "$i" >"$A/$i-refusal.log" 2>&1; then exit 1; fi
  grep 'ValueError: control size or domain' "$A/$i-refusal.log"
done
for i in G0 G1; do "$NGPY" "$D/rim_control.py" "$A" "$i"; done
```

Run the score again after regenerating the reference. The Gmsh messages
about initial negative distortion precede the common L4/L5 curvature repair
and the numerical Bernstein screen. The repaired STEP discretization is not
the rational CAD domain. No file in this study is a new application format.

## Inspect the archived fitted C5 pressure field in FieldCraft

This reads **J3-R / Tq6**. It does not open a `.sc`, run a desktop preview,
or use a Cartesian stiffness matrix. The archive is a postprocessing view,
not a CAD-bound solve button. It is not valid on an edited model. Keep the
source nets and displacement archive for direct physical evaluation.

Use the above scientific environment with `vtk` and a compatible external
result reader (tested with the FieldCraft 0.10.1 study build). From the root:

```bash
export D=$PWD/scripts/experiments/recipe_field
export PYTHONPATH=$PWD:$PWD/scripts:$D:$PWD/scripts/experiments/recipe_hex:$PWD/scripts/experiments
export OPENBLAS_NUM_THREADS=1
python3 -m unittest -v test_fitted_view
# Set FC to the directory containing fieldcraft and fieldcraft-cli.
A=build/c5-fitted-view
python3 "$D/fitted_view.py" "$A" --cli "$FC/fieldcraft-cli" --stress
python3 "$D/fitted_view.py" "$A" --cli "$FC/fieldcraft-cli" --stress --skin
env -u SCT_STUDY_INPUT -u SCT_STUDY_WORKER "$FC/fieldcraft" "$A/C5-P-IGA-L3-volume-VM.fieldcraft"
```

Without `--cli`, omit `--stress` and open the VTU in ParaView. With `--cli`,
the project opens on displacement. `--stress` explicitly adds a second
project starting on the pointwise von Mises field. A colour maximum is
**not a qualified peak**. The writer never invents an equilibrium indicator.
See the [original failed gates](../../../docs/results/recipe-turn-thb.md).

The volume draws one straight-sided display hex per field span (49,218).
The skin draws only the 2,736 physical faces with 4 × 4 display tiles per
face, independent of the interior hierarchy. Both use the same curved maps,
affine-corrected THB coefficients and their physical gradients at vertices
and parametric centres. They retain separate traces at every macro join.
The linear display may show facets or nonmatching intermediate edges;
the viewer interpolates samples, not the underlying rational maps. For a
localization check use the direct physical probes, not a cursor maximum.
Every export repeats the unique inverse and all eight archived tensor
profiles (17,792 locations) before writing. The ZIP receipt identifies the
stream digest, coefficient snapshot and `.problem.json`, **not** a plug-in
UUID or a mutable study. Do not attach an h0 worker to this archive.
