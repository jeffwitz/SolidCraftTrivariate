# Desktop execution of native elasticity studies

Kind: Capability.

The Linux desktop companion accepts one audited native feature revision and
one displacement job in `solidcraft_mechanical_job_v1` from the plugin.
The immutable address is the native feature UUID and SHA-256 revision. The
worker rechecks both against the sidecar bytes, copies those bytes and the
job to a fresh study directory, and invokes `scripts/solve_native.py`.
Every solve produces its own result folder under `PROFILE/simulation-results/`,
outside the plugin file grant. The receipt includes the native body digest,
revision, study ID, engine, field, job SHA-256 and output directory.
There is no change to document or history serialization.

For eligible new h0 studies the Rust automatic profile defaults to
[physical Q2 C¹](physical-grid.md) with Rust history and chart verification
and a NumPy/SciPy solve. The receipt identifies the actual field, solver
and grid. Automatic studies outside the supported clamp or loading class
can use fitted continuity after a recorded preflight decision. Explicit
C⁰ and existing fitted refinements remain available. G+Smo and MFEM
accept the independent polynomial Q2/C0 field on their supported regular
geometry. Their executables are optional. The solver enforces geometry,
selection, material and quadrature contracts. This adapter adds no
geometric tolerance. Unsupported inputs produce an explicit failed study.
Engine installation does not imply admission of any individual body.

## Launch and outputs

For the packaged Linux desktop use SolidCraft 0.52.0 with its CLI, Python 3,
NumPy, SciPy, the VTK Python bindings and FieldCraft with its CLI (0.10.1). ParaView is an optional alternative. On Debian/Ubuntu
the Python packages are `python3-numpy python3-scipy python3-vtk9`. Extract
the workstation tarball and run this command **inside the extracted kit**:

```sh
./Lancer-SolidCraft.sh
```

This opens a new document in an isolated profile. In SolidCraft create a native
extrusion, choose the Simulation workspace, set the material, select the
support and load faces, and press **Calculer**. **État du calcul** reports the
solve and **Résultats** opens the completed study in FieldCraft. Select **ParaView (VTU)** in that dialog to open the saved VTU instead. Change field, color scale and deformation settings in the post-processor. Keep the launcher running.
To reopen a saved design in the same profile, run
`./Lancer-SolidCraft.sh /path/to/design.sc`. By default this script keeps
the profile in `$XDG_DATA_HOME/solidcraft-trivariate/simulation`, or under
`$HOME/.local/share` when XDG_DATA_HOME is unset. You may pass an explicit
`--profile /path/to/profile` if its sidecars live elsewhere.

From a source checkout run `scripts/launch_solidcraft_edges.sh`. It
builds the kernel, Rust solver, regular-parent preparer and plugin.
Configure optional executables on PATH as `gismo_elasticity` and
`solve_nurbs`, or supply their absolute paths through `SOLIDCRAFT_GISMO`
and `SOLIDCRAFT_MFEM`. `SOLIDCRAFT_RUST_POLYNOMIAL` and
`SOLIDCRAFT_PREPARE_REGULAR` can override the standard build locations.
These process settings are controlled by the local launcher.

The desktop dispatches solve and open actions via dedicated files in its
existing companion grant. Plugin requests cannot supply executables or
output paths. The current solution is associated with a plugin-generated
study identity covering the revision, selections, material, engine, field,
quadrature and analysis h level. The h level is companion request metadata;
`solidcraft_mechanical_job_v1` remains unchanged. The plugin checks this against its current study before
enabling results. The companion checks it against its latest completed
receipt again before opening a post-processor. A new run keeps prior snapshots and
logs. An interrupted or refused study is reported as such. A visualization
error retains the solver JSON and numerical summary.

Each successful study retains `feature.json`, `job.json`, `solve.log`,
`receipt.json` and the driver's `solution/` outputs. Field export also
uses NumPy, SciPy and VTK. On first opening, the companion converts the VTU of the current solve into a FieldCraft archive in that study directory. Reopening the study reuses the saved archive. Set `FIELDCRAFT_BIN` and `FIELDCRAFT_CLI` to the matching installed binaries if they are outside PATH. A failed conversion or unavailable application leaves the completed solution available for a retry or explicit opening with ParaView.
The mechanical model uses mm, MPa and N.

## Verification

Run `python3 -m unittest discover -s tests -p test_native_simulation_bridge.py -v`.
The seeded transport test varies 50 job/revision pairs over all three
engines using stub solvers. Other tests cover unexpected fields and engines,
digest failures, stale openings, simultaneous consumers and preservation of
old results. Those tests exercise the companion independently of the
end-to-end desktop reception.

The Linux kit build also runs the following from the source checkout:

```sh
/usr/bin/python3 scripts/check_native_simulation_kit.py /path/to/extracted-kit \
  docs/reviews/s56-singular-rust/reception.zip /path/to/new-reception-folder
```

This installs the packaged plugin in an isolated profile, runs the companion
from an unrelated working directory, confirms that it used the distributed
Rust binary, compares the filleted pocket against the independent SciPy
reference and reads its VTU. It tests the installation and transport using a
stored history. Creating the pocket and setting its loads interactively is
covered by the separate SolidCraft UI reception.
