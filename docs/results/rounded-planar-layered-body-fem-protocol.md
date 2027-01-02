# Claim. Code_Aster references for six rounded planar layered bodies

**Frozen protocol, 2027-01-01.** This is a finite Code_Aster reference
benchmark. It is not a solver qualification or a comparison claim about IGA.
Freeze this file in a commit before generating STEP files or running a
mechanical solve. Do not change case definitions after the first solve.

## Corpus and geometry source

Use the six public fixture histories on base revision
`b4727085dd2fd7db40aac45bc77e3f3bd9427f5a`:

```text
tests/fixtures/rounded_planar_layered_body/histories/rod_tangent.json
tests/fixtures/rounded_planar_layered_body/histories/lever_tangent_top.json
tests/fixtures/rounded_planar_layered_body/histories/rod_three_eyes.json
tests/fixtures/rounded_planar_layered_body/histories/rod_web_from_minus_10.json
tests/fixtures/rounded_planar_layered_body/histories/tube_on_plate.json
tests/fixtures/rounded_planar_layered_body/histories/flange_eight_holes.json
```

The ordered corpus is `rod_tangent`, `lever_tangent_top`,
`rod_three_eyes`, `rod_web_from_minus_10`, `flange_eight_holes`, then
`tube_on_plate`. `rod_tangent` is the first run. `tube_on_plate` is held
out from runner and mesh-script development and is run last with its
already frozen case definition.

For each case, replay the history JSON directly with SolidCraft CLI 0.63.0
and export one STEP solid. This STEP is the independent B-rep operand for
the Code_Aster run. Do not export the trivariate fixture or an IGA result
as the FEM geometry. Before meshing, retain the exact CLI command and
STEP SHA-256; verify one solid, the fixture's published SolidCore volume
within relative `1e-6`, all named groups below, and that every probe lies
on the named STEP boundary. A failed geometry or group check is a failed
case; do not replace or retag its geometry after seeing a solve.

## Material and static problem

Use millimetres, newtons and megapascals; isotropic, small-strain linear
elasticity with `E = 210000 MPa` and `nu = 0.30` for all six bodies. One
static load step per body; no gravity, contact, plasticity or additional
loads. Constrain all three translations to zero on every support group.
Apply the stated total Cartesian force as a constant Cartesian traction
of `force / loaded-face-area` over the entire load group. This fixes the
resultant and the load integration rule before any measurement.

| Case | Fixed support | Total applied force | Displacement probe (mm) |
|---|---|---|---|
| `rod_tangent` | `F8:side` | `F10:side`, `(1000, 0, 0) N` | `(236, 0, 47)` |
| `lever_tangent_top` | `F4:side` | `F5:side`, `(1000, 0, 0) N` | `(9, 90, 18)` |
| `rod_three_eyes` | `F8:side` | `F10:side`, 1000 N in the direction from the `F8` bore centre to the `F10` bore centre | `c10 + 18 d, z = 47`, where `d = (c10 - c8)/||c10 - c8||` in the XY plane |
| `rod_web_from_minus_10` | `F4:side` | `F5:side`, `(1000, 0, 0) N` | `(236, 0, 47)` |
| `flange_eight_holes` | `F6:side` (all eight bolt bores) | `F10:bottom`, `(0, 0, -1000) N` | `(15, 0, 20)` |
| `tube_on_plate` (held out) | `F1:bottom` | `F2:top`, `(0, 0, -1000) N` | `(31.25, 0, 63)` |

For the three-eye probe, `c8 = (0, 0)` mm, `c10 = (342.76, -82.68)` mm,
and the probe's XY position is `c10 + 18 d` mm. The probe is on the loaded
bore at mid-thickness. For `tube_on_plate`, the probe is midway across the
annulus between radii 25 and 37.5 mm. For `flange_eight_holes`, it is
midway across the annular counterbore floor between radii 12.5 and 17.5
mm. The history identities, not geometric guessing from a mesh, define
all groups.

## Code_Aster and mesh settings

Use the installed `/home/jeff/Code/SolidCraftTrivariate/build/aster-pixi-home/bin/run_aster`
and require its reported version to be exactly 18.2.1. Use one OpenMPI
rank and one OpenMP thread, `MECA_STATIQUE`, a 3D mechanical model,
second-order `TETRA10` volume elements, and the MUMPS direct solver.
Retain the complete command, environment version report, Code_Aster log,
mesh node/element counts, and raw energy and displacement values for
each solve.

Use Gmsh 4.15.2 for STEP import and tetrahedral meshing. Let `D` be the
diagonal of the independent STEP bounding box, measured by the same STEP
reader used to validate the operand. Run the fixed uniform target-size
ladder `h = D/14`, `D/22`, and `D/34` mm, in that order, for every case.
Use the 3D Delaunay algorithm (`Mesh.Algorithm3D = 1`),
`Mesh.MeshSizeMin = h/12`, `Mesh.MeshSizeMax = h`,
`Mesh.MeshSizeFromCurvature = 16`, `Mesh.ElementOrder = 2`, and
`Mesh.HighOrderOptimize = 1`. Do not add support or edge grading.
Insert only the frozen displacement probe before meshing; verify that
this does not change the STEP boundary, named face groups or volume.

## Recorded quantities and convergence gate

For each of the three meshes, record the total strain energy in N mm, the
three displacement components and displacement magnitude at the frozen
probe in mm, maximum displacement magnitude in mm, displacement DOFs,
mesh target size, mesh counts, STEP and case-input hashes, and the exact
command line. Keep raw per-mesh values; do not compare stress maxima,
which are not a convergence gate for this benchmark.

The convergence gate is strict: between the `D/22` and `D/34` meshes,
the relative change in both total strain energy and probe displacement
magnitude must be **less than 0.1%**. Compute each change as
`abs(q_fine - q_coarse) / abs(q_fine) * 100`. Both quantities must pass.
If either does not pass, retain the failed gate and report the raw values;
do not loosen the threshold, alter the load/support/mesh settings, or add
an unregistered mesh level. Any failed or infeasible solve remains a
failure, never a silent skip.

## Independence and resources

No IGA result, native solver result or IGA-derived mesh setting may be
used to choose or adjust geometry, supports, loads, probes or the mesh
ladder. Only Code_Aster produces the numerical values in this benchmark.
Run one mesh at a time, check available disk before each mesh, preserve at
least 100 GiB free, and stop if that reserve would be crossed. Keep
concise solver logs and receipts. Remove only temporary mesh and solver
files created by the current run after preserving their command and raw
values. Do not overwrite a completed result on restart.
