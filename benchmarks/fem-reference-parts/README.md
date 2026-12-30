# Reference parts for finite element comparison

Nine parts from finite element manuals and hexahedral meshing collections, rebuilt
as native spline volumes and compared with Code_Aster. This is an engineering
comparison, not a qualification of the solver.

![Parts](figures/parts.png)

Measured on 30 December 2026 with kernel `0f953529`, FieldCraft fork `651ab0ce`
and Code_Aster 18.2.1 (conda-forge).

## Parts and differences from their source

| Case | Source | Difference from the source |
|---|---|---|
| `abaqus_lug` | Connecting lug, *Getting Started with Abaqus*, section 4.3 | None. Half model, two solutions added (see below) |
| `ansys_corner_bracket` | Corner bracket, *Ansys Structural Tutorial* | 3D instead of plane stress. The resultant of the tapered pressure is spread over the whole pin hole |
| `calculix_stepped_shaft` | `Linear/StressConc`, [CalculiX-Examples](https://github.com/calculix/CalculiX-Examples) | Large end fully fixed. The source fixes it axially |
| `hexme_bridge` | `s09o_bridge`, [HexMe](https://github.com/cgg-bern/hex-me-if-you-can) | None (volume 200.913 in both) |
| `mambo_s1_plate` | MAMBO S1 in HexMe | Base plate only, square lower-left corner. No tube, no foot |
| `mambo_s9_rod` | MAMBO S9 in HexMe | Two eyes out of three. Narrower, tapered web. The source web edges meet the large and middle eyes at about 6 degrees, not tangentially |
| `mambo_m1_flange` | MAMBO M1 in HexMe | Four holes out of eight, round boss instead of the slotted one |
| `mambo_s22_lever` | MAMBO S22 in HexMe | No oblique rib, no 3 mm rounds, partly squared eyes |
| `mambo_s8_fork` | MAMBO S8 in HexMe | No 5 mm rounds |

The MAMBO parts and the bridge come without loads. Those in `cases/` are ours.

## Published values

| Quantity | Published | Native splines | Code_Aster here |
|---|---:|---:|---:|
| Lug, vertical displacement at the bottom of the hole (mm) | 0.314 to 0.315 | 0.315 | 0.315 |
| Lug, largest von Mises stress on the lower half of the bore (MPa) | 345 to 346 | 347 | 340 |
| Shaft, largest principal stress in the fillet (MPa) | 219 | 231 | 218 |

![Local stress](figures/local_stress.png)

**The fillet stress of the shaft is not acceptable yet.** It is 6 % too high and
drops from 219 to 156 MPa between 35 and 40 degrees along the arc, where
Code_Aster falls smoothly from 192 to 178 MPa. With 122,000 unknowns the
drop was still 210 to 164 MPa. It sits near the middle of the arc, where
the constructor lands a cell corner flattened to 180 degrees. That
landing is the likely cause and has not been tested separately.

## Strain energy

With fixed supports and applied loads both methods underestimate the energy, so
the largest value is the most accurate.

![Energy](figures/energy_by_unknowns.png)

| Case | Best Code_Aster (unknowns) | Best splines (unknowns) | Splines / Code_Aster |
|---|---:|---:|---:|
| `abaqus_lug`, step ANTI | 2330.26 (28k) | 2333.94 (37k) | +0.16 % |
| `ansys_corner_bracket` | 6.02117 (28k) | 6.02353 (63k) | +0.04 % |
| `calculix_stepped_shaft` | 5133.22 (168k) | 5132.69 (49k) | -0.01 % |
| `hexme_bridge` | 0.099983 (205k) | 0.100050 (37k) | +0.07 % |
| `mambo_s1_plate` | 2.42698 (108k) | 2.43110 (112k) | +0.17 % |
| `mambo_s9_rod` | 318.79 (249k) | 321.19 (107k) | +0.75 % |
| `mambo_m1_flange` | 7.6158 (232k) | 7.6946 (208k) | +1.04 % |
| `mambo_s22_lever` | 9.3833 (424k) | 9.2854 (28k) | -1.04 % |
| `mambo_s8_fork` | 12.897 (272k) | 12.680 (34k) | -1.68 % |

On the lever and the fork the splines are more accurate than uniform tetrahedra
with a similar number of unknowns, but refinement at concave edges is refused by the
stiffness budget (9.6 million blocks). Code_Aster then goes further. On the
flange, refining the supports costs many unknowns for little gain.
All runs are in [`results.csv`](results.csv).

Solve times are left out: the FieldCraft binary was a development build.

## Parts refused today

`refused/` holds small public histories for the constructor.

| History | Answer |
|---|---|
| `rod_web_from_minus_10` | `unresolved one-sided vertex` |
| `rod_web_from_0` | Accepted. **Same solid as the previous row**, only the hidden ends of the web box differ |
| `lever_tangent_top` | `curved_skeleton_span_budget_exceeded`: straight edge tangent to both eyes. The contact points are exact integers |
| `lever_open_top` | Accepted. The same lever without the tangent edge |
| `tube_on_plate` | `unresolved one-sided vertex`: a plate edge crosses the tube wall |
| `flange_eight_holes` | `nonpositive planar corner`, after about one minute. Integer centres at (±35, ±35) are refused too (`section_patches_holes_not_separable`), centres at (±30, ±40) are accepted: rounding is not the cause |
| `rod_three_eyes` | `unresolved one-sided vertex` |

They point to causes. Do not add a treatment per part.

## Method

- **Same solid.** FieldCraft exports the STEP file that Gmsh meshes for Code_Aster.
- **Code_Aster.** Quadratic tetrahedra, three uniform sizes, then up to three sizes refined
  near supports and concave edges. Meshes above 700,000 unknowns are skipped.
- **Splines.** Uniform grids, grids refined at supports (`native_clamps`) and at supports
  and concave edges (`native_edges`).
- **Lug.** The published load presses on the lower half of the bore only, which is not a
  separate CAD face. The half part is solved with 25 MPa and symmetric, then
  antisymmetric conditions on the mid-plane. Their sum is 50 MPa on the lower half and none on the upper half.
  Its energies come from a run without the bore sampling points, which refine the tetrahedra locally.
- **Units.** N, mm, MPa, mJ.

## Run again

```sh
python build_histories.py && python build_cases.py && python build_refusals.py
# copy fieldcraft_case.rs to crates/engine/examples/ of the FieldCraft fork
cargo build --release -p fieldcraft-engine --example fieldcraft_case
# environment with the conda-forge packages code-aster, gmsh and python-gmsh
python run_all.py path/to/fieldcraft_case out
python summarise.py out
```
