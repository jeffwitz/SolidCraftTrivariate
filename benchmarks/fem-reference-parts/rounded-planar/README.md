# Rounded planar body FEM references

The protocol is frozen in `docs/results/rounded-planar-layered-body-fem-protocol.md`.
Each `case.json` records its fixture history path and SHA-256, named STEP path
and SHA-256, material, load, supports, probe and the frozen uniform mesh ladder.
`export_named_step.py` replays that SolidCraft command history and appends the
built-in `file.export_step` command with persistent face names enabled. Keep
the exported STEP and its face-transfer receipt beside the case input.

`case.json` separates the short Code_Aster group names from the persistent
STEP face identities. Its `source_selections` records the original SolidCraft
selection; `sets` records the exact persistent faces that the STEP reader and
mesher must transfer into each solver group. Before meshing, `step_check.py`
resolves these identities through the independent OCCT transfer and verifies
that each frozen probe lies on the trimmed face in `probe_set`, within
`1e-6 * STEP bounding-box diagonal`. A lost, duplicate, ambiguous or off-face
identity is a refusal.

Gmsh and Code_Aster run in separate environments because their shared
dependencies conflict. Run `code_aster_case.py` under a Python environment
with Gmsh 4.15.2 and NumPy, passing the installed Code_Aster `profile.sh` and
Python executable with `--aster-profile` and `--aster-python`. The solver
subprocess drops the mesher's `PYTHONPATH` and `LD_LIBRARY_PATH` before it
loads the Code_Aster profile. The runner archives the command file, version
report, raw solve output and mesh receipt; it deletes the temporary mesh when
the individual run ends. Only one mesh is run at a time, and the runner checks
the 100 GiB free-space reserve before meshing.
