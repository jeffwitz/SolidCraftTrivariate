# Automatic THB on the crossed cut

**Both profiles at 0.5 mm pass the frozen localization checks.** The
adaptive physical C¹ solution uses **80,469 free displacement DOFs**
and the independent whole-body FEM uses **995,340**. Both choose the
right tip on the first section and the left tip on the second. The
automatic run stopped at the requested depth. The indicators had
not stabilized.

[Protocol](adaptive-grid-protocol.md) · [Measured values](adaptive-grid/comparison.json) ·
[All pilot checks](adaptive-grid/pilot-checks.json) ·
[Compressed CLI result](adaptive-grid/result.json.gz) ·
[Capability and limits](../capabilities/physical-grid.md#automatic-physical-thb-refinement)

## Elapsed time on the whole solid

These are the original observations. The [accelerated replay](../reviews/thb-moments.md)
reports the later calculation and command times for the same two THB fields.

| Field | Free displacement DOFs | Calculation (s) | Full command (s) |
|---|---:|---:|---:|
| Physical C¹ grid | 14,316 | 31.98 | Unrecorded |
| Transverse THB | 65,970 | 288.39 | 303.13 |
| Automatic THB | 80,469 | 767.53 | 782 |
| FEM P2 with local P3 (P5) | 995,340 | 105.78 | 107.13 |

The calculation includes assembly, solution and equilibrium checks.
IGA starts with certified charts. FEM starts by reading an existing mesh.
The automatic time includes four pilot solves, marking and the final
solve at the requested quadrature order, with all integrals recomputed.

The full command includes the calculation, startup and output. It includes
chart certification for THB and volume sampling for FEM. Mesh generation
and the separate section plots are outside both timers. These single runs
used different work budgets and cannot establish a speed ranking.
See the [nine FEM timings](crossed-localization.md#fem-convergence-and-failures)
for the mesh and enrichment sequence.

## What selected the cells?

The solver used only the original geometry, the mechanical job and the
resource limits. It started with two transverse levels on sampled concave
walls. Each subsequent pass marked the smallest set of leaves accounting
for half the squared equilibrium indicator. This includes the divergence
of stress in the material and traction mismatch on the natural boundary.
The third level also retains the narrow curvature band. The last two
levels split in all three directions. The masks cover complete supports
and keep clamp pairs together. Only the displacement space changes.
The 622 certified charts stay intact.

![Physical THB cells in the geometry pilot and the final run](../rtd/reference/physical-thb-grid.png)

The inspection plane and the tip zoom were selected for plotting only.
The [theory](../rtd/reference/cad-to-iga.rst#place-the-next-functions-without-a-reference-solution)
explains why an indicator based on internal traction jumps alone would
be ineffective here. The pilot has no access to the FEM fields, tip
locations or profile samples. This is a known case from prior work.

| Maximum depth | Volume order | Leaves | Free DOFs | Energy (N mm) | Indicator | Marked before closure |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 6 | 15,756 | 42,849 | 1.881183 | 0.32201 | 87 |
| 3 | 6 | 20,094 | 51,720 | 1.883666 | 0.22451 | 171 |
| 4 | 6 | 24,657 | 58,797 | 1.884638 | 0.17188 | 395 |
| 5 | 6 | 39,300 | 80,469 | 1.886660 | 0.12497 | stop |
| 5 | 16 | 39,300 | 80,469 | 1.886693 | 0.12514 | order check |

The order-6 surface tensor change between the last two pilots was 16.25%
on the fixed natural-face samples. The last ratio of 0.12514 is an
indicator, **not a 12.5% error estimate**. A separate generated test
changes the direction of traction on the same solid. The geometry mask
stays the same and the next mechanically selected mask changes.

## Compare after marking is complete

Use the [original P5 FEM](crossed-localization.md#fem-convergence-and-failures)
with 179,655 tetrahedra, quadratic displacements enriched locally to
degree three and 995,340 free displacement DOFs. P5 identifies the run.
The comparison uses the archived FEM samples with verified hashes. No
FEM solve was repeated or used to select the grid. All DOF counts in
this report refer to the full solid after constraints.

![Physical profiles and FEM with free DOF counts](adaptive-grid/traces.png)

Each row below compares 2,224 identical material stations. L² is the
discrete norm of the von Mises difference divided by the corresponding
FEM norm. Peak differences use the FEM peak as denominator. The last
column measures straight-line distance between winning stations.

| Y (mm) | Offset (mm) | THB 80,469 (MPa) | FEM 995,340 (MPa) | Peak difference | Profile L² | Separation (mm) |
|---:|---:|---:|---:|---:|---:|---:|
| −19.4705 | 0.5 | 6.5550 | 6.5930 | 0.576% | 0.676% | 0.207 |
| −14 | 0.5 | 6.4543 | 6.4718 | 0.269% | 0.659% | 0.052 |
| −19.4705 | 1 | 4.9987 | 4.9687 | 0.605% | 0.485% | 0.000 |
| −14 | 1 | 4.7592 | 4.8006 | 0.863% | 0.597% | 0.107 |

The first 1 mm FEM peak switched lobes during mesh refinement. Its
location remains excluded even though the last two methods now select
the same station. The 0.5 mm locations were checked within 0.75 mm
and both the peak and profile discrepancies within 5%.

**The prior transverse strategy did better on these two 0.5 mm traces.**
With [65,970 free DOFs](physical-thb.md), it selected the same samples as
the 995,340-DOF FEM. Its L² differences were 0.500% and 0.586%. The
original [14,316-DOF grid](crossed-localization.md) had 47.94% and
48.78%. Local equilibrium marking addresses a different objective from
maximizing accuracy on two preselected curves. The new mode is optional.

![Shared XZ windows and signed differences for 14,316 and 80,469 IGA DOFs and 995,340 FEM DOFs](adaptive-grid/maps.png)

The 0.05 mm rasters include samples much closer to the wall. All three
fields share the 0–16 MPa scale. Signed differences use ±0.25 MPa.
No display mesh, nodal averaging or smoothing enters either comparison.

| Y (mm) | Left THB / FEM (MPa) | Right THB / FEM (MPa) | Peak separation (mm) | Raster L² |
|---:|---:|---:|---:|---:|
| −19.4705 | 12.868 / 12.977 | 15.242 / 15.220 | 0.255 | 1.032% |
| −14 | 13.040 / 13.189 | 14.842 / 14.768 | 0 | 1.095% |

Both raster checks pass. The winning tip at Y = −14 mm changes with
offset. The sharp slot end and the true surface maximum remain unresolved.
The largest displayed number cannot establish the global peak.

### Failed pilots and quadrature

Retrospective checks of the 42,849-DOF geometry pilot fail. Against
the same 995,340-DOF FEM, two profile peak discrepancies exceed 5%
and both raster peak discrepancies exceed 18%. The second raster
selects the opposite tip. The remaining pilots pass those particular
gates. Their outcomes were read after the grid had been chosen.
Selecting a pilot using these comparisons would invalidate the test.

The order-16 strain energy is 0.404% below the P5 value of 1.894341 N mm.
The relative algebraic residual is 1.01 × 10⁻¹³ and force imbalance
4.07 × 10⁻¹². Volume and loaded area are 166928.990218 mm³ and
3066.947842 mm². The final integration used 652,963,840 volume points.
At fixed extension and face order 16, changing the volume order to 10
changes the energy by 0.0000222% and the four profiles by 0.080–0.108%
in relative L². Both orders pass the original checks. This tests
integration on the same space only.

## Reproduce

Protocol commit `495615b5`. The implementation is in `453ecbca`.
Python 3.12.3, NumPy 2.4.4 and SciPy 1.17.1 were used with separately
installed LP64 MKL for factorization. The timings above refer to the
public CLI run. The first run reused
integrals on identical pilot grids and batched the final volume moments
by chart. A second run through the public CLI recomputed all integrals.
The marked cells match exactly and the largest coefficient difference
is below 1.7 × 10⁻¹³ mm. The archive contains the full CLI result.
The fixed-extension check reused the batched order-16 and order-10
moments. The commands below recompute them from the native inputs.

```bash
set -e
export A="$HOME/solidcraft-artifacts/adaptive-replay"
R="$PWD/docs/results"
S="$PWD/scripts/experiments/crossed_localization"
mkdir -p "$A"
unzip "$R/crossed-localization/inputs.zip" -d "$A"
export PYTHONPATH="$PWD/scripts:$PWD/scripts/experiments"
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
cargo build --release --locked --offline --example physical-grid-cells
# Optional when LP64 libmkl_rt.so.3 is on the library search path
export SCT_THB_DIRECT=mkl MKL_NUM_THREADS=3 MKL_THREADING_LAYER=GNU OMP_NUM_THREADS=3
python3 scripts/solve_native.py --model "$A/feature.json" --job "$A/job.json" \
  --engine rust --adaptive-thb --max-dofs 90000 --thb-levels 5 --output "$A/solve"
cp "$A/solve/result.json" "$A/result.json"
python3 "$S/levels.py" "$A/result.json" "$A/grid.png"
```

Omit the MKL export for the default SciPy SuperLU backend. The adaptive
solve needs no FEM installation. For a retrospective check, generate the
[original FEM data](../../scripts/experiments/crossed_localization/README.md)
in a separate folder. Point `FEM` at that folder. For the archived data
verify the [input hashes](physical-thb/fem.sha256).

```bash
(cd "$R/adaptive-grid" && sha256sum -c run.sha256)
python3 "$S/adaptive.py" "$A" "$FEM" "$A/report"
python3 "$S/thb_figures.py" "$FEM" "$A/report/automatic.npz" "$A/report"
```
