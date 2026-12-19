# Bonded offset sleeve — replay

[Protocol](../../../docs/results/bonded-skin-crossing-protocol.md) ·
[Results](../../../docs/results/bonded-skin-crossing.md). Research scripts for
one benchmark. The physical area, material assignment and travel are checked
on the solved tetrahedral meshes, not on OCC mass estimates.

Use the [previous environment](../dirichlet_crossing/README.md), with Gmsh
4.15.2 and `MKLROOT` set to the LP64 MKL virtualenv. `PREV` is the output
of `sketch_offset_crossing/core.py 6 9` on this case: only the old homogeneous
stiffness diagonals determine the retained bulk functions. No previous
solution is used. `$A` is the original [opening-bevel](../opening_bevel/README.md)
export with native.step and probes.npz. Verify those files before running.
Start at checkout root, with the environment activated. Serial execution
recommended to avoid overlapping large sparse FEM factorizations.

```bash
set -eu
R=$PWD E=$PWD/scripts/experiments
S=$E/bonded_skin_crossing
export PYTHONPATH=$S:$E/dirichlet_crossing:$E/sketch_offset_crossing:$E/sketch_offset_space:$E/opening_bevel:$E:$R/scripts:$R/tests/references:$E/crossed_localization
export SCT_THB_DIRECT=mkl MKL_THREADING_LAYER=GNU MPLBACKEND=Agg
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
ruff check "$S" "$E/sketch_offset_crossing/bands.py"
cd "$(mktemp -d)"
ln -s "$A/native.step" "$A/probes.npz" .
grep -E 'native.step|probes.npz' "$R/docs/results/opening-bevel-fit/inputs.sha256" | sha256sum -c -
python3 "$S/phases.py" 9 6
python3 "$S/mesh_skin.py" coarse .5 4.5
python3 "$S/mesh_skin.py" fine .35 3.6
sha256sum coarse.msh fine.msh > meshes.sha256
for level in coarse fine; do
  MKL_NUM_THREADS=3 OMP_NUM_THREADS=3 python3 "$S/reference.py" "$level"
done
python3 "$S/solve_skin.py" "$PREV"
python3 "$S/observe.py"
python3 "$S/compare_skin.py"
python3 "$S/test_skin.py" -v
python3 "$S/profiles.py"
python3 "$S/plot_bond.py"
```

The archived mesh digests are provenance, not portable byte identity gates.
Never reuse a solution on a regenerated mesh. `reference` first verifies
coverage, area and material selection at all stations and only then solves.
`test_skin.py Checks.test_raw Checks.test_control -v` and `profiles.py` can
also run from the archived result directory. `plot_bond` needs the local
q9 coefficients. Restrict results to the tested coordinate frame and tool
order. `profiles` and `plot_bond` subsets are descriptive diagnostics only;
the four full lines and both full sleeve faces are always scored.
