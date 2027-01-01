# Claim. Code_Aster TETRA10 references for six rounded planar bodies

## Result

The six public SolidCraft histories were exported to named STEP solids,
checked against their published SolidCore volumes, and solved with Code_Aster
18.2.1 using uniform Gmsh TETRA10 meshes at the frozen `D/14`, `D/22`, and
`D/34` target sizes. All 18 solves completed. **None of the six cases passes
the frozen convergence gate**: both total energy and displacement magnitude
at the designated probe must change by less than 0.1% between `D/22` and
`D/34`. No additional mesh level was run.

These are finite FEM reference data, not a converged reference set and not a
quantitative IGA-versus-FEM accuracy claim. The prescribed gate remains failed.

## Frozen setup and preflight

The protocol is
[`rounded-planar-layered-body-fem-protocol.md`](rounded-planar-layered-body-fem-protocol.md),
committed before geometry export and solving. It fixes the six fixture
histories, their order, material (`E = 210000 MPa`, `nu = 0.30`), support and
load faces, resultant forces, probes, TETRA10 formulation and the three mesh
sizes. `rod_tangent` was first; the held-out `tube_on_plate` was run last.
No IGA result was used to choose or adjust any FEM input.

The histories were replayed with SolidCraft CLI 0.63.0 and exported with
persistent face names. The OCCT transfer check and Gmsh import found one
solid per STEP and the expected named faces. Relative STEP-to-SolidCore volume
differences were at most `2.42e-10`. Each probe was checked against its
declared, trimmed `LOAD` face; the largest measured distance was
`5.86e-14 mm`, below the preflight envelope `1e-6 * D`. Exact history and STEP
hashes, group maps, probes, and mesh ladders are in each case's `case.json`
and `surfaces.json`.

## Results

`|u|` is the magnitude of the three displacement components at the frozen
probe. `D` is the diagonal of the imported STEP bounding box. The two changes
are computed as `abs(q_D34 - q_D22) / abs(q_D34) * 100`.

| Case | Displacement DOFs (`D/14`, `D/22`, `D/34`) | Energy (N mm), coarse → fine | Probe `|u|` (mm), coarse → fine | Δ energy | Δ probe | Gate |
|---|---:|---:|---:|---:|---:|---|
| `rod_tangent` | 12,006 / 19,128 / 44,964 | 0.1527408734 / 0.1535467990 / 0.1552647742 | 4.1474536e-4 / 4.1630902e-4 / 4.2142630e-4 | 1.1065% | 1.2143% | fail |
| `lever_tangent_top` | 22,467 / 28,365 / 51,555 | 2.0151992555 / 2.0337580739 / 2.0491833454 | 1.2040984e-2 / 1.2163309e-2 / 1.2249733e-2 | 0.7528% | 0.7055% | fail |
| `rod_three_eyes` | 23,286 / 24,483 / 35,652 | 0.8294011805 / 0.8313229688 / 0.8352244094 | 4.4559093e-3 / 4.4647006e-3 / 4.4946911e-3 | 0.4671% | 0.6672% | fail |
| `rod_web_from_minus_10` | 10,692 / 17,859 / 42,003 | 0.1872362175 / 0.1878776870 / 0.1900440915 | 5.1014085e-4 / 5.1228166e-4 / 5.1810062e-4 | 1.1399% | 1.1231% | fail |
| `flange_eight_holes` | 93,195 / 113,784 / 157,731 | 0.1372321562 / 0.1379540524 / 0.1397394060 | 2.8772700e-4 / 2.9019602e-4 / 2.9319580e-4 | 1.2776% | 1.0231% | fail |
| `tube_on_plate` | 11,814 / 20,907 / 52,596 | 0.0565791585 / 0.0567109067 / 0.0568640392 | 1.1436528e-4 / 1.1461257e-4 / 1.1493474e-4 | 0.2693% | 0.2803% | fail |

The energy and probe displacement increase monotonically on the three fixed
levels for all six cases. This does not establish that the finest result is
converged; the prescribed changes remain above threshold. The raw maximum
displacement, probe vector and stress tensor, element counts, target sizes,
commands, versions and logs are retained under
[`rounded-planar/`](../../benchmarks/fem-reference-parts/rounded-planar/), one
`runs/mesh-*` directory per solve. Solver logs are gzip-compressed without
loss; their uncompressed SHA-256 is recorded in `run.json`. Temporary mesh
files were not retained.

## Fillet stresses and scope

The frozen probes are chosen for displacement and lie on the named load
faces, not at fillet stress hot spots. The protocol does not use a maximum
stress gate. Stress values in the raw probe output therefore do not qualify
stress concentration for these six bodies.

The earlier, separate [public FEM replay of `calculix_stepped_shaft`](public-fem-replay/README.md)
does address the observed fillet jump. Its independent axisymmetric reference
is about 216.5–216.8 MPa at the peak. On the submitted IGA field, the one-sided
principal-stress gap at the internal station remains about 55.5 MPa as the
query approaches the station; the adjacent parents are regular, so the data do
not support attributing it to a collapsed 180-degree cell. With the CAD maps
held fixed, field refinement toward the arc and both tangent contacts reduces
the measured gap to 0.17 MPa and the sampled profile error to at most 0.98%.
That points to under-resolved displacement gradients near a regular
multi-block junction on this shaft. The refinement was designed after seeing
this case, so it remains exploratory and does not qualify every fillet or a
product default. The current six-case campaign adds no local fillet-stress
claim.

## Reproduction

Each public history and its digest is named in `case.json`. Re-export with
`benchmarks/fem-reference-parts/export_named_step.py`, then run
`benchmarks/fem-reference-parts/code_aster_case.py` with the adjacent
`surfaces.json`. Gmsh 4.15.2 and Code_Aster 18.2.1 are installed in separate
Pixi environments; the exact runner command, versions, STEP and input hashes
are recorded per mesh. The runner checks the 100 GiB free-space reserve before
each mesh and archives only small solver records after the temporary mesh is
removed.
