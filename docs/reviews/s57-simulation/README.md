# Native mechanical simulation in the SolidCraft desktop

The 0.6.0 plugin was exercised in isolated SolidCraft 0.52.0 graphical sessions. Starting with an empty document, the connected desktop controls created an 8 × 8 × 5.25 mm extrusion, attached a circular sketch and cut the solid. For the pocket, the opening was filleted at 0.0625 mm. Camera rays picked the live bottom and upper faces. Separate mouse trials opened the Simulation workspace, entered its material, support, load and solve dialogs and opened the F3D result. The host command trace accompanies the numerical runs.

| Document | Engine | Persistent parents | Free DOFs | Strain energy (N·mm) |
|---|---|---:|---:|---:|
| Pocket, 2 mm depth | Rust | 5 | 438 | 0.00269657379617 |
| Pocket, depth edited to 1.5 mm | Rust | 5 | 438 | 0.00267457159151 |
| Through cut | Rust | 4 | 144 | 0.00276954083235 |
| Same through cut | G+Smo | 4 | 144 | 0.00276954083235 |
| Same through cut | MFEM | 4 | 144 | 0.00276954083235 |

The saved pocket revisions have different geometry digests. Both are closed. Their measured host volumes are 329.711474 and 331.282270 mm³. Changing depth invalidated the previous study; status returned uncomputed before support and traction were selected again. All three regular-part runs have identical geometry and effective job digests. The isotropic material has E = 70000 MPa and ν = 0.33. Traction is (0.25, 0, −1) MPa in the native axes. Quadrature order is 16.

[Download the reception archive](reception.zip). It includes five saved documents, their sidecars, effective jobs, CAD audits, VTUs, solver results, captures and a file manifest. Each case group includes a companion directory for use with its own desktop profile. Open the VTUs directly in ParaView. Displacement is in mm, cell stress in MPa and reaction in N. Interior cell stress values preserve jumps across C0 interfaces.

The [desktop script](desktop_reception.py) drives the real application through its connected control port. Run it on a fresh isolated graphical session for each case with arguments `pocket PROFILE PORT OUTPUT` and `regular PROFILE PORT OUTPUT`. See the [companion launch instructions](../../capabilities/desktop-native-simulation-companion.md). Physical ribbon clicks were checked separately from these scripted runs. The viewer opens in a separate window. A material or geometry edit requires a current study before opening its results.
