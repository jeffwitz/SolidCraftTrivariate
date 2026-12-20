# Selective axial C¹ on the blind floor: whole-solid FEM comparison

**Claim / offline C5 only** · [frozen protocol](axial-floor-fem-protocol.md)
`0c395820` · [scores](axial-floor-fem/scores.json) · [reproduction](#reproduction)

**Use the axial construction as a kinematic control, not as the L0 accuracy
default.** Both partitions eliminate the selected strain and energy jumps
at numerical precision. Both pass the global response checks. Both smooth
spaces **fail** the frozen local pressure test in the central layer band:
5.64% → 7.84% tensor difference to L5. Across all six spaces even the
original opening profiles miss the 3% limit. Only 6/16 floor group/load
pairs have sufficient FEM agreement to grade, and the changes between
layouts are smaller than the FEM spread. **Neither layout is shown
superior.** [Next decision](../blockers/2026-12-20-axial-floor-fem.md).

## What was selected, and when?

We do **not** choose faces from a solved stress field, a colour or the rank
of a point test. The candidate is the closing plug of the blind sweep.
Require straight, positive, conforming product spans with exactly the same
transverse map through the stack, verified from the control nets. On
**all three internal layer planes** (at 3, 6, 7.75 mm behind the floor),
request physical C¹. There is no request beyond this stack. No material
interface is crossed. The selection is sufficient for the construction
below, not an optimal classifier or a conclusion about other faces.

| Common C5 geometry | H | A |
|---|---:|---:|
| Cells | 6,574 hexes | 6,542 hexes + 16 prisms |
| Internal faces in the whole solid | 18,354 | 18,302 |
| Selected joins (1,031.068 mm²) | 192 quads | 168 quads + 12 triangles |
| Other internal plug faces, left C⁰ | 444 | 404 |
| Plug mantle, left C⁰ (711.573 mm²) | 136 | 136 |
| Other interfaces, left C⁰ | 17,582 | 17,582 |
| Complete axial nodal lines | 291 | 267 |

H is the [J3-R](recipe-cross-web.md) geometry. A retains the envelope and
product layers but changes only the two [turn fans](blind-floor-prisms.md).
The nominal layer lengths are 3, 3, 1.75, 0.25 mm. We inherit their
geometric checks; the integration-point determinant test here is not a map
regularity proof. The previous [all-face rank obstruction](physical-trace-budget.md)
stands. These are **complete trial spaces**, not the earlier compact modes.

### Isolating the change of trial space

* **0**: unrefined corrected displacement space, C⁰ between cells.
  Q2 on hexes; P2 on the triangle times Q2 along a prism. The field
  contains a geometric residual \(G-I_2G\) times interpolated vertex
  gradient fits. It reproduces physical affine fields. C⁰ is a minimum,
  not a prescribed discontinuity.
* **b**: same unknowns and C⁰, but on every selected axial vertex edge
  interpolate its endpoint fits by \(s(t)=3t^2-2t^3\), not by \(t\).
  Extend the difference into **all** incident cells with the transverse
  linear vertex hat. Reversal uses \(s(1-t)=1-s(t)\). This change is
  needed because the original correction may spoil derivative continuity
  even on an admissible polynomial line. This is the matched control.
* **1**: keep exactly b's correction. On each whole axial Q2 line,
  retain its two end values and one middle Bernstein control per span.
  At a join of lengths \(h_i,h_{i+1}\) use the endpoint
  \((h_{i+1}b_i+h_i b_{i+1})/(h_i+h_{i+1})\), where \(b_i\) is the
  middle **control**, not a midpoint value. This equates the physical
  derivatives. The transverse shape does not change along the stack,
  \(G-I_2G\) is independent of the axial variable there, and both
  endpoint derivatives of \(s\) vanish. The **whole** gradient therefore
  matches, including the affine correction. This is a face argument, not
  certification by a few quadrature samples.

Each disjoint line has nine scalar slots replaced by six independent
ones. If all resulting nodal values vanish, each span polynomial and
all retained controls vanish, so the injection \(Z\) has full column rank.
The perimeter lines are included, and \(Z\) acts through every incident
cell and every affected reconstruction stencil. The base and top masks
are disjoint from the lines. Thus \(V_1\subset V_b\), and in vector
notation the reduced stiffness is \(Z^T K_b Z\) with the componentwise
extension of \(Z\). We assemble it directly by element. **No nesting
with 0 is assumed.** There is no smoothing after solution, new geometry,
THB refinement, penalty, or stress recovery.

## Mechanics and independent control

Homogeneous linear elasticity, \(E=70,000\) MPa, \(\nu=0.33\), base fixed.
**P**: 1 MPa downward on the upper planar face. **U**: replace pressure
by uniform \(u_z=-0.001235415760227482\) mm there, with free tangential
motion. In U use the imposed rows of \(Ku-f\) for the signed reaction;
tables show its magnitude. Check equilibrium on free rows, load balance,
work and physical boundary traces. The same 1,318 scalar slots have
prescribed travel for all six spaces. No partial loading here.

We solved all six solids for P and U at orders six and four: 24 assembled
SPD systems plus two independent Bernstein H0 runs. Order six is primary.
Use tensor Gauss, with Duffy weights for the prism; order five on both
sides of **every** internal face for jumps, order seven on supports.
Compare against **existing** NGSolve FEM fields, not another fitted
partition or the immersed results. L4 and L5 label two independent-of-fit
mesh levels, **not** polynomial degrees. The L5 mesh has 180,346 tetrahedra,
999,087 free components for P and 989,443 for U. [P reference](opening-bevel-fit/metrics.json)
· [U reference](dirichlet-crossing/platen-fem.json). No new FEM solve
or stronger reference was introduced after seeing the errors.

### Whole-body FEM comparison

Order six, free displacement components after essential conditions. Signed
relative differences to FEM; response is energy in P and absolute reaction
in U, **not** energy in both cases.

| Space | Free P | P (N mm) | P difference | Free U | U (N) | U difference |
|---|---:|---:|---:|---:|---:|---:|
| FEM L5 | 999,087 | 1.894483679 | — | 989,443 | 4,490.425627 | — |
| H0 | 168,765 | 1.891999396 | −0.131132% | 167,447 | 4,491.237543 | +0.018081% |
| Hb | 168,765 | 1.891999391 | −0.131133% | 167,447 | 4,491.237555 | +0.018081% |
| H1 | 166,146 | 1.891922457 | −0.135194% | 164,828 | 4,491.378412 | +0.021218% |
| A0 | 168,117 | 1.891999361 | −0.131134% | 166,799 | 4,491.237627 | +0.018083% |
| Ab | 168,117 | 1.891999354 | −0.131135% | 166,799 | 4,491.237640 | +0.018083% |
| A1 | 165,714 | 1.891922433 | −0.135195% | 164,396 | 4,491.378468 | +0.021219% |

**All pass the 1% response check.** Relative to b, 1 removes 2,619 / 2,403
components on H / A (three joins × three components × number of lines).
The signs have a variational explanation. Under fixed force the smaller
space is less compliant, so its equilibrium strain energy is lower. Under
imposed displacement with zero external force the smaller admissible set
raises the minimum strain energy and the reaction magnitude. At both orders
and on both partitions those signs hold. In both tests this moves the
response slightly **away** from L5. Neither the signs nor the global
agreement qualify the stresses. L5 is a numerical comparator, not exact
truth; different geometry approximations and quadrature also preclude a
variational ordering **against** FEM.

### Where continuity worked

Area-weighted root mean square of the one-sided traction difference on a
common normal, in MPa. Compare mantle, selected and remaining on the same
physical surfaces in H/A. The lateral surfaces differ with the partition.

| Load | Space | Selected | Lateral | Mantle | Remaining |
|---|---|---:|---:|---:|---:|
| P | H0 | 0.124298 | 0.065780 | 0.456404 | 0.080395 |
| P | Hb | 0.124299 | 0.065781 | 0.456405 | 0.080395 |
| P | H1 | 9.12e−14 | 0.056524 | 0.455121 | 0.080667 |
| P | A0 | 0.124299 | 0.066214 | 0.456258 | 0.080395 |
| P | Ab | 0.124301 | 0.066211 | 0.456250 | 0.080395 |
| P | A1 | 7.62e−14 | 0.056880 | 0.454995 | 0.080667 |
| U | H0 | 0.128410 | 0.061166 | 0.494324 | 0.131101 |
| U | Hb | 0.128412 | 0.061166 | 0.494325 | 0.131101 |
| U | H1 | 7.52e−14 | 0.051563 | 0.490724 | 0.131256 |
| U | A0 | 0.128399 | 0.061584 | 0.494138 | 0.131101 |
| U | Ab | 0.128403 | 0.061583 | 0.494128 | 0.131101 |
| U | A1 | 6.92e−14 | 0.051901 | 0.490553 | 0.131256 |

The maximum sampled jump on the selected faces in 1 is below 6.83e−13
MPa. On those faces the maximum across the four smooth runs of the RMS
strain jump is below 1.18e−18, the RMS jump in energy density
\(W=\tfrac12\sigma:\varepsilon\) is below 2.01e−19 MPa, and the area
mean of \(J=\tfrac12[\sigma]:[\varepsilon]\) is below 4.68e−32 MPa.
For example Hb in P gives 1.54e−6, 7.03e−7 MPa and 9.53e−8 MPa,
respectively. These are **different** quantities; \([W]\) can vanish
when the other two do not. At these homogeneous C⁰ interfaces, with
\(a=[\partial_n u]\), the check uses \([\nabla u]=a\otimes n\) and
\(J=\tfrac12([\sigma]n)\cdot a\), independently also using normal and
shear compliance. Largest absolute numerical discrepancy over the identity
checks: 1.77e−17 or less. All-face displacement gap below 6.26e−18 mm;
selected basis gradient-column mismatch below 5.76e−13 in the readback.

**Not a global elimination of jumps.** Lateral and mantle RMS fall in
both loads, but the remaining faces rise slightly. The remaining P peak
rises from 5.155 to 5.220 MPa at the same sampled point (16.422, 15,
35.322) mm; U remains about 11.44 MPa elsewhere. Individual peak locations,
areas, counts, and all four diagnostics are in the [H](axial-floor-fem/H-jumps.json)
and [A](axial-floor-fem/A-jumps.json) records. A sampled maximum is not a
continuous bound and a jump is not an error against FEM.

## Independent local comparison

1,632 new fixed physical points: four fractions of each of the 34 footprint
arcs, six depths at 0.63 mm inward and three lip/wall populations at each
of two positive offsets. No probe on a crease, no rescaling of loads,
replacement or averaging. `Band` denotes the central runs, `ends` the two
four-arc turn fans combined. Layer points sit on opposite sides of each
of the three selected planes. `Lip in` and `Lip out` are behind the floor,
respectively inside and outside the footprint; `wall` is in the material
alongside the cut before the floor. All fitted inverses have a unique
strict numerical owner, 70 points in wedges for A. Max position discrepancy
8.28e−14 mm or less. Searching the overlapping curved tetrahedral hulls
reassigned one L4 and two L5 owners **without moving points**; minimum
barycentric coordinates exceed 6.36e−6. The original P4, P5, U5 tensor
controls were recovered identically. [Inversions](axial-floor-fem/fem.json).

For each population use the pooled Euclidean norm of the raw tensor
difference divided by the pooled norm of the L5 tensor, and separately
the same definition for von Mises (VM) and displacement. The table shows
**tensor / VM in percent**, not a maximum or a pointwise relative mean.
If the tensor difference between L4 and L5 exceeds 5%, the population is
unresolved regardless of the fitted solution. Otherwise require both
stress differences ≤10% and no increase of more than 2 percentage points
relative to that layout's 0. Evaluate against unrounded values.

| Load / resolved group | n | L4 vs L5 | H0 | Hb | H1 | A0 | Ab | A1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| P layers, band | 624 | 3.46 / 1.30 | 5.64 / 2.88 | 5.64 / 2.88 | **7.84 / 4.08** | 5.64 / 2.88 | 5.64 / 2.88 | **7.84 / 4.08** |
| P layers, ends | 192 | 2.03 / 0.98 | 4.59 / 1.43 | 4.59 / 1.43 | 4.55 / 2.51 | 4.64 / 1.42 | 4.64 / 1.42 | 4.71 / 2.58 |
| U layers, band | 624 | 2.11 / 0.89 | 3.82 / 2.29 | 3.82 / 2.29 | 5.42 / 3.08 | 3.82 / 2.29 | 3.82 / 2.29 | 5.42 / 3.08 |
| U layers, ends | 192 | 1.17 / 0.55 | 3.56 / 1.86 | 3.56 / 1.86 | 3.38 / 2.45 | 3.65 / 1.88 | 3.65 / 1.88 | 3.48 / 2.48 |
| U lip in, ends | 64 | 4.14 / 2.54 | 7.48 / 4.55 | 7.48 / 4.55 | 7.91 / 4.29 | 7.62 / 4.65 | 7.63 / 4.65 | 8.00 / 4.37 |
| U lip out, ends | 64 | 4.18 / 2.41 | 8.20 / 6.02 | 8.20 / 6.02 | 8.59 / 6.24 | 8.20 / 6.00 | 8.20 / 6.00 | 8.59 / 6.22 |

![Raw differences, including all unresolved regions and both independent controls](axial-floor-fem/comparison.png)

**Two failures**: H1 and A1 on the pressure band. The 2.193-point increase
in tensor difference is above the 2-point gate even though 7.84% is below
10%. Against b the increases are 2.1930 and 2.1932 points; going from 0 to b
changes no blind-floor tensor score by as much as 0.007 points. The shift
is associated with the restriction of the trial space rather than just
modifying the correction. U shows a 1.60-point increase there and passes.
The P layer-band increase is smaller than the L4/L5 spread of 3.46%; the
failure to clear a predeclared screen **does not establish the true error
ranking**. Even the sign of a local change may depend on the observable:
U layer-end tensor differences drop slightly in 1 but VM differences rise.

**Ten of sixteen group/load pairs remain unresolved**: P both lips and
wall in both regions, U both lips in the band and wall in both regions.
The 5.058% P outer end lip is retained as unresolved; the U central wall
spread reaches 31.305%. All these values are shown above in grey and
retained in the scores. Across the six variants this gives 34 passes,
2 failures and 60 unresolved comparisons. No selection from the exposed
points, no statement about a wall peak, fatigue or prism superiority.

![Raw von Mises stress at 136 unshifted sites per depth, two loads](axial-floor-fem/profiles.png)

Each panel projects the two sides onto the same X coordinate; symbols may
overlap. The raw samples explain why a small response error is insufficient.
For example on the P band the sampled VM maximum at the same site is
1.8542 MPa for FEM, 1.8046 for H0 and 1.7807 for H1. On the U band the
maxima are 2.2024, 2.1541, 2.0841 MPa, and H0/H1 shift by 2.31/2.22 mm
from the reference station. The corresponding pooled U displacement
differences are just 0.159% and 0.192%. See `peak_xyz`, `fem_peak_xyz`,
`shift_mm` and `displacement` in [scores](axial-floor-fem/scores.json) for
all groups, including the unresolved ones.

### Controls away from the floor

**All 12 opening checks fail.** Across both offsets, A/B opening profiles
and six variants, VM differences are 3.434–3.651% in P and 4.000–4.376%
in U (3% per-line target). This already occurs on H0. The floor change
is not a fix for the unrefined opening field. The 2,220 exposed rim sites
are diagnostics only; original L4/L5 tensor spread exceeds 5% in both
straight and tapered regions under either load. No change to the
[stronger rim study](mixed-bezier.md) or to the immersed controls.

## Resource and numerical controls

Order-six estimates of matrix condition in the 1-norm (millions),
raw / diagonally scaled on the free system. We use a short Hager-style
inverse-norm estimator with the SPD factor, **not** a certified condition
number, eigenvalue ratio or bound on accuracy. The coordinates change:
0 and b use nodal values, 1 has axial Bernstein middle controls. This
is not the earlier isolated fixed-mantle matrix.

| Space | P raw / scaled | U raw / scaled | P / U factor + solve (s) |
|---|---:|---:|---:|
| H0 | 6.676 / 2.161 | 3.982 / 1.464 | 32.6 / 33.2 |
| Hb | 6.676 / 2.161 | 3.982 / 1.464 | 35.2 / 37.0 |
| H1 | 6.542 / 2.192 | 3.882 / 1.449 | 31.5 / 28.4 |
| A0 | 6.646 / 2.155 | 3.962 / 1.426 | 31.8 / 38.0 |
| Ab | 6.646 / 2.155 | 3.962 / 1.426 | 31.4 / 31.4 |
| A1 | 6.522 / 2.188 | 3.869 / 1.446 | 29.8 / 30.5 |

These do not establish a uniform conditioning improvement. Per-system
JSONs give the unrounded quantities, assembly times and process high-water
RSS (≤4.16 GiB here, 15 GiB ceiling). Each geometry/order process reuses
unchanged cell matrices after 0. Timings exclude the condition estimate,
setup and readback, and processes overlapped: no cost parity inference.

* All 24 SPD solves completed. Maximum relative free residual 5.03e−13,
  imbalance 1.56e−13 or less, work error below 4.12e−14, affine mismatch
  below 4.49e−13. Zero sampled base motion, top relative travel discrepancy
  below 1.78e−15 and nonzero tangential motion under U. Maximum nodal
  discrepancy with the separately assembled historical Bernstein H0 solution
  below 1.25e−15 mm. No negative determinant in the quadrature checks.
* Integrated volume 166,926.145551 mm³ and pressure area 3,066.947011 mm²
  on both q6 layouts. The largest relative q4/q6 response change is
  0.000304%; the largest blind-floor group tensor change is 0.00858%.
  Both checks pass. These are sensitivity tests, not certified quadrature
  errors or a substitute for FEM mesh convergence.
* Solver `b397f166`, new reference and point reader `9c35f8fe`, jumps
  `8e6a4a5f`, scores and tests `df023953`, figures `9d4e6208`. The original
  C5 geometry, other studies and old points were exposed. The end groups
  and A mechanical results were not used to select the construction. The
  50 seeded manufactured sweeps alternate curved boxes and wedges, including
  unequal lengths and reversed axes. Check full column rank, projected
  stiffness against b, affine work against analytic volume and both traces.
  The wrong-lift counterexample and rejection tests are retained. These
  are not 50 whole-solid comparisons. No native solver or paper changes.

## Reproduction

[Directory](axial-floor-fem/) · [FEM input digests](axial-floor-fem/FEM-INPUTS)
· [archive hashes](axial-floor-fem/SHA256SUMS). All paths below start at
the project root. As in the [field replay](../../scripts/experiments/recipe_field/README.md),
use a separate working directory. CPython 3.12.3, NumPy 2.4.4,
SciPy 1.17.1 and gmpy2 2.3.2 for the fitted mechanics and score. Only
the figures used `-s` with system NumPy 1.26.4, SciPy 1.11.4 and
Matplotlib 3.6.3 here. No new solve, external FEM vectors or VTK needed for this check:

```bash
export E=$PWD/scripts/experiments
export T=$E/recipe_trace C=$PWD/docs/results/axial-floor-fem R=$PWD/build/axial-replay
export PYTHONPATH=$T:$E/recipe_field:$E/recipe_hex:$E:$PWD
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=3 OMP_NUM_THREADS=3
mkdir -p "$R"
(cd "$C" && sha256sum -c SHA256SUMS)
python "$T/axial_score.py" "$C" --check
cp "$C"/{scores.json,sites.npz,fem.npz,??[PU]6-stress.npz} "$R/"
python -s "$T/axial_plot.py" "$R"
```

Fractions, not percent, in `scores.json`. `[HA][0b1][PU][46].npz:u`
contains the three solved coefficients per scalar index, including
prescribed values; `1` uses the reduced coordinates. `*-stress.npz`
contains `xyz`, `near` (MPa), `u` (displacement at the new points, mm),
`opening` and `rim` raw tensors. `sites.npz` includes the group and
`positions` (arc index, fraction, signed inward offset, axial depth).
`fem.npz` contains stress `P4`, `P5`, `U4`, `U5` (the suffix is the mesh
level here) and corresponding displacements with `u` suffix. External
opening and rim comparison arrays are the existing tracked studies.

To regenerate the whole fitted solution from the recipe, retain `fem.npz`
from the check above (and copy `fem.json` for its locator log). The solver needs MKL as described in the
field replay (`MKLROOT` points at the prefix with the runtime libraries).
The first two lines below are just for the rank tests inherited from the
unloaded study. Use a fresh directory, not the tracked archive.

```bash
export TRACE_LIB=$R/rank.so
g++ -Wall -O3 -std=c++17 -fPIC -shared src/exact/sparse_rank.cpp -o "$TRACE_LIB"
export LD_LIBRARY_PATH=$MKLROOT/lib:$LD_LIBRARY_PATH MKL_THREADING_LAYER=GNU
python -m unittest -v test_axial test_traces test_floor_prisms test_rim test_imposed
python "$T/axial_sites.py" "$R"
python "$T/axial_bern.py" "$R"
for k in H A; do
  for q in 6 4; do python "$T/axial_solve.py" "$k" "$q" "$R"; done
  python "$T/axial_jumps.py" "$R" "$k"
  python "$T/axial_read.py" "$R" "$k"
done
python "$T/axial_score.py" "$R"
python -s "$T/axial_plot.py" "$R"
```

For **stress/jump readback only**, copy the archived solution `.npz`
files, run JSONs, the two `bern-*.json` files and the two `bern-*.npy`
files into `$R` and omit `axial_bern.py` and `axial_solve.py`. Resource
counters and low bits may vary across machines. `--check` compares the
saved numbers exactly on the original stack, not new timing measurements.

Optional independent reference re-evaluation uses the existing locked
L4/L5 meshes and vectors in the external `mixed-sweep` tree `$SWEEP`;
`NGPY` is the NGSolve interpreter from the mixed study. Do not mix the
fitted and FEM Python environments. Run after creating `sites.npz` and
before the score. This is a new physical readback, not a new FEM mesh.

```bash
(cd "$SWEEP" && sha256sum -c "$C/FEM-INPUTS")
PYTHONPATH=$E/crossed_localization:$PYTHONPATH:$PWD/scripts:$PWD/tests/references \
  "$NGPY" "$T/axial_fem.py" "$R" "$SWEEP/opening-fit" \
  "$SWEEP/cartesian-band-control/mesh4" "$SWEEP/dirichlet-crossing"
```

## Validation record

* On `9e080aa8`: 28 targeted unit tests above, `ruff check` and
  `ruff format --check` on the trace study, `make check`, and
  `make check-published-geometry` (67 fresh gallery reproductions and
  255/255 recipe replays) passed. The first publication run at `9d4e6208`
  failed on the then-unregistered **prior** `physical-trace-budget/maps.zip`.
  The final check covers both VTP members against the frozen manifest
  instead of exempting them; no change to the maps or solid geometry.
* Recomputed all station owners, stresses and jumps directly from archived
  displacements, and regenerated the scores and both figures exactly. All
  87 archive digests and seven external input digests matched. A separate
  NumPy deviatoric-stress and tensor-norm calculation recovered all 96
  local verdicts. The numerical and repository checks do not override the
  failed scientific gates.
