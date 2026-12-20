# A stronger independent stress reference for the blind floor

**Claim / C5 only** · [freeze](floor-oracle-protocol.md) `14f14ba6` ·
[raw data](floor-oracle/) · [scores](floor-oracle/scores.json) ·
[follow-on trial fixed at the same time](cubic-axial-protocol.md)

**14 of 16 group/load comparisons meet the predeclared 5% FEM agreement
criterion on each panel, up from six.** The median tensor difference also
falls on both panels. This qualifies a stronger *local comparator*, not a
converged solution. The long wall is still unresolved in P and U. Keep
those probes, do not rank there or infer a peak at the physical crease.
This does not rescore the [previous trial](axial-floor-fem.md).

![FEM stress spread and median local diameters on both panels](floor-oracle/spread.png)

## What changed

No fitted stresses, basis or solution were used to make or select either
mesh. Gmsh HXT on the checked STEP, quadratic geometry and second-order
NGSolve displacements throughout; no local p upgrade. The sketch wire
samples only drive a **size field** at the re-entrant edge and in the
backing, not fitted geometry in this solve. Same homogeneous isotropic
law (70,000 MPa, ν=.33), clamped base, top 1 MPa pressure P or top z travel
−0.001235415760227482 mm with free slip U. The same geometry screen,
curvature repair, grouping, supports and SPD backend as the independent
[G controls](mixed-bezier.md). L4/L5 are separate, older controls with
opening-focused enrichment. These pairs are not a nested refinement sequence.

| Graded mesh | Edge h (mm) | Tetrahedra | Quadratic nodes | Free P / U | Volume (mm³) | Loaded area (mm²) |
|---|---:|---:|---:|---:|---:|---:|
| N0 | .12 | 167,450 | 259,219 | 772,515 / 762,961 | 166926.386191 | 3066.954253 |
| N1 | .07 | 222,646 | 342,295 | 1,021,743 / 1,012,173 | 166926.397528 | 3066.954253 |

N1 admitted on the first attempt, .09 skipped by the minimum ratio, N0
admitted on the first eligible coarser attempt. No rejected mesh or field.
The shared geometric repair adjusted 85 N1 and 73 N0 midside nodes before
admission. N0 and N1 each required one inverse owner correction, not a
point move. The smallest final barycentric coordinate exceeded 1.55e−5;
maximum inverse discrepancy below 3e−14 mm. On the new panel the median
straight-corner tetrahedron diameter fell from 1.806 to 1.628 mm in the
layer band and from .679 to .601 mm in the wall band. The nominal edge
size is **not** a statement of the resolution at a probe. See
[selection](floor-oracle/selection.json) and the per-site diameter arrays.

| Whole-solid response | L5 | N0 | N1 | N0 vs N1 |
|---|---:|---:|---:|---:|
| P strain energy (N·mm) | 1.89448368 | 1.89438492 | 1.89443274 | 0.00252% |
| U absolute reaction (N) | 4490.42563 | 4490.34802 | 4490.31513 | 0.00073% |

All three global comparisons are below .5%. Relative residual, balance,
work and prescribed-trace diagnostics below 4e−13. Peak process memory
8.32 and 11.45 GiB respectively, below 15. Solver records: [N0](floor-oracle/N0.json),
[N1](floor-oracle/N1.json). These are not continuum, integration or cost bounds.

## Station evidence

1,632 old and 1,632 disjoint new sites. Each uses all 34 original arcs,
four fractions per arc, three lip/wall quadrants at two positive distances
and six planes behind the lip. The 26 long-run arcs and eight turns are
reported separately. No samples on the sharp edge, no stress averaging
across cells. The metric is 100 times the Euclidean norm of all stacked
3×3 tensor differences divided by the corresponding norm for the finer
solution. The same calculation is archived for von Mises and displacement.
No panel, load, group or mesh-pair pooling for the verdicts.

| Panel (16 group/load pairs each) | Median L4/L5 → N0/N1 | Worst L4/L5 → N0/N1 | Median L5 vs N1 | P / U wall band N0/N1 |
|---|---:|---:|---:|---:|
| Original | 7.31 → 2.56% | 31.30 → 10.92% | 5.74% | 9.60 / 10.92% |
| New (primary) | 5.81 → 2.23% | 28.47 → 9.99% | 4.41% | 9.22 / 9.99% |

This change matters for interpreting the fitted comparison. For example,
on new pressure probes along the inner lip, L5 differs from N1 by 7.10%,
while N0 differs from N1 by 3.04%. A low N0/N1 difference by itself cannot
rule out shared bias. The median for an even population interpolates the
middle two values. Use the complete tables above and both pairs separately.
No change to the immersed controls, kernel, manuscript or THB.

## Reproduction

Use the [axial study environments](axial-floor-fem.md#reproduction), with
NumPy/SciPy for the fitted scripts and a separate `NGPY` (Gmsh 4.15.2,
NGSolve 6.2.2608, NumPy 2.5.5) for independent tetrahedra. From the repo root:

```bash
export E=$PWD/scripts/experiments
export T=$E/recipe_trace O=$PWD/docs/results/floor-oracle R=$PWD/build/floor-oracle-replay
export PYTHONPATH=$T:$E/recipe_field:$E/recipe_hex:$E:$PWD
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=4 OMP_NUM_THREADS=4
mkdir -p "$R"
(cd "$O" && sha256sum -c SHA256SUMS)
python "$T/oracle_score.py" "$O" --check
cp "$O/scores.json" "$R/"
python -s "$T/oracle_plot.py" "$R"
```

This requires no new solve. `sites.npz` records physical coordinates,
group, panel, arc number, parameter, signed inward distance and depth;
`N[01][PU].npz` contains `xyz`, `near` (MPa) and `u` (mm). The prior
`fem.npz` uses the [same naming as before](axial-floor-fem.md#reproduction).
The large meshes and raw FEM vectors are external, not required for this
comparison. Their hashes, the STEP and the historical FEM inputs are in
[FEM-INPUTS](floor-oracle/FEM-INPUTS) relative to the `mixed-sweep` tree
`$SWEEP`. With those inputs, run a separate vector and location check:

```bash
export FE=$E/crossed_localization:$PYTHONPATH:$PWD/scripts:$PWD/tests/references
(cd "$SWEEP" && sha256sum -c "$O/FEM-INPUTS")
cp "$O"/{N*.npz,N?.json,sites.npz} "$SWEEP"/floor-oracle/* "$R/"
PYTHONPATH=$FE "$NGPY" "$T/oracle_solve.py" "$R" --replay
```

Or rebuild from STEP plus the seven prior files instead, using an empty
`$R`. Geometry must be admitted before running either load. Do not use
`--check` against timings, mesh identifiers or a different numerical stack.

```bash
python "$T/oracle_sites.py" "$R"
PYTHONPATH=$FE "$NGPY" "$T/oracle_solve.py" "$R" "$SWEEP/opening-fit" \
  "$SWEEP/cartesian-band-control/mesh4" "$SWEEP/dirichlet-crossing"
PYTHONPATH=$FE "$NGPY" "$T/oracle_mesh.py" "$R" "$SWEEP/opening-fit/native.step"
for k in N0 N1; do PYTHONPATH=$FE "$NGPY" "$T/oracle_solve.py" "$R" "$k"; done
python "$T/oracle_score.py" "$R"
python -s "$T/oracle_plot.py" "$R"
```

## Checks

* On `5f83dd0a`, `make check` and `make check-published-geometry`
  passed (67 fresh gallery reproductions, 255/255 recipe replays).
* On `d5c62325`, 30 tests (`python -m unittest -q test_axial test_traces
  test_floor_prisms test_rim test_imposed test_oracle`), Ruff lint and
  format, score replay, plot replay with `python -s` (Matplotlib 3.6.3),
  16 archive and 14 external digests, and exact recovery of all four
  graded point files directly from meshes and vectors passed. Initial
  export exposed a NumPy boolean serializer and a load-label lookup in
  the figure; both were fixed without changing fields or verdicts.
