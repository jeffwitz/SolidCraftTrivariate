# Fitted rational refinement: energy recovers, stresses fail

[Primary protocol](fitted-rational-ladder-protocol.md) `b37d2f22`, implementation
`7b996f42`; secondary diagnostic frozen at `b35d8496`, implemented at
`9316bd68`. [All fourteen measurements](fitted-rational-ladder/metrics.json) ·
[stop note](../blockers/2026-12-18-fitted-refinement.md).

**Neither fitted construction qualifies.** Grading reproduces the global energy
within 1% but both fits overpredict the primary peaks, miss the winning end
on B and fail the original interface tests. This is not a no-go result for
fitted IGA. No new THB hierarchy, physical C¹ constraints, background grid,
geometry edit, smoother or solver default was introduced.

![Direct 0.5 mm stress profiles](fitted-rational-ladder/tips.png)

Windows of 201 stations around each x extremum in cyclic station order;
signed distance sums successive chords. The two graded lines almost coincide.
Scores use all 2,224 stations per line, not just these windows.

## What was compared

Two already known fits of the same rounded history: [bridge](independent-sweep-rails.md)
(66 logical C⁰ joins, 554 working charts) and [fan](turning-sweep.md)
(54, 566). Their local boundary approximations differ slightly. The job and
independent archived enriched P5 tetrahedral reference are the same as in
[wall-field-fem](wall-field-fem.md): full base clamp, −1 MPa on the horizontal
top only, E=70,000 MPa, ν=0.33. P5 energy 1.89434086 N mm, 995,340 free
components. No FEM rerun. B was reserved for scoring after primary code
freeze, not a blind design; the secondary experiment follows the known failure.

* N: existing extracted rational field. T: enlarge to complete cubic patch
  numerators over the same denominator, identifying trace controls on actual
  contacts only. This **releases** derivative ties even on originally smooth
  contacts. The labels 66 and 54 describe geometry, not field continuity.
* L: add midpoints on long tensor strips, propagating knots through tangential
  neighbours. M: midpoint in all directions, four subtriangles per triangular
  section, matching triple knots on corresponding tensor strips. Other new
  tensor knots are simple. Through-prism refinement is tensor product.
* G: separate branch from L, **not** a refinement of M. Insert four extra
  simple knots on long strips marked by the near-parallel test in the protocol.
  The marker uses the map, never the stress or FEM stations. No arbitrary
  chart orientation or general B-rep support is claimed.
* Prolong homogeneous controls; use the resulting weights for the rational
  displacement functions. The spline identities preserve the map; evaluation
  and solution are floating point. Integrate elasticity over each child
  (Duffy for prisms), order 16 on the load, diagonal scaling and direct SPD
  solve. A preliminary floating-point cap test missed part of the load
  (1,268.72 mm² on N bridge); those runs were discarded. Terminal faces are
  now selected by exact parent data and inherited by boundary children.
  Both loaded areas are 3,066.939 mm² vs 3,066.957 in P5.

## Energy and raw stresses

Order 6 on intermediate spaces; primary results for M and G at order 9.
Errors in percent: absolute relative strain energy error, relative discrete
L² von Mises errors at 0.5 mm. Maxima and area-weighted RMS in MPa refer
only to the original working contacts. No equal-cost or rate comparison.

| Fit | Level | Free | Energy (N mm) | Error | A | B | Tensor max | Tensor RMS | Traction max |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
|66|N|14,919|1.807545|4.58|24.89|25.49|181.54|8.89|147.24|
|66|T|54,996|1.840771|2.83|19.69|20.45|198.59|10.57|158.19|
|66|L|79,344|1.864037|1.60|14.66|15.16|245.49|9.99|195.79|
|66|M|133,725|1.863440|1.63|14.80|15.29|239.12|9.54|189.96|
|66|G|189,456|1.887913|0.34|6.53|6.61|83.96|4.23|68.59|
|54|N|15,141|1.803427|4.80|24.99|25.61|180.84|8.67|146.67|
|54|T|56,130|1.836306|3.06|19.80|20.60|4,523.41|68.85|3,450.77|
|54|L|81,027|1.863059|1.65|14.69|15.18|3,036.10|41.03|2,390.91|
|54|M|136,317|1.862405|1.69|14.83|15.32|1,208.13|23.11|854.88|
|54|G|193,731|1.886756|0.40|6.54|6.61|2,104.61|31.37|1,608.89|

At **fixed order 6**, M energies were 1.864421 and 1.863444 respectively;
the small L to M reversal above mixes orders. All four terminal order pairs
pass the prescribed sensitivity checks (energy changes <0.056%, VM profiles
<0.61%). This does **not** hold as a statement about jump stability. Over
all runs the largest relative residual and imbalance were 5.78e−10 and
3.47e−11 or less, and the sampled coordinate-gradient identity defect was
below 3.85e−9. The reported diagonal ratio is **not** a condition number.
The native q6 rows are not the previous higher-order native scores.

| Line | P5 peak MPa | 66 G peak | 54 G peak | 66 / 54 G profile errors % | Both G winner distances mm |
|---|---:|---:|---:|---:|---:|
|A 0.5|6.593|7.843|7.839|6.53 / 6.54|0.845 (correct end)|
|B 0.5|6.472|7.589|7.585|6.61 / 6.61|42.113 (wrong end)|
|A 1|4.969|5.899|5.896|6.89 / 6.89|1.287 (reference location unresolved)|
|B 1|4.801|5.642|5.639|7.08 / 7.08|42.470 (diagnostic)|

All 8,896 stations invert on both atlases. Every graded profile and peak
fails the 5% bounds. Neither 0.5 mm position passes the 0.75 mm gate.
In contrast the [prior immersed fan control](atlas-global-fem.md) at 54,114
free components yielded 0.600% / 0.703% primary profile errors and 0 / 0.052 mm
motion. That is a different field, not a rerun here.

## Where continuity fails

Independent traces on 4×4 interior Gauss points per original contact and
separately per new internal contact. RMS uses the surface Jacobian as weight;
original faces retain their fixed parent sample grid, **not** a composite
rule resolving all children. Values are sampled differences, not maxima over
whole surfaces or stresses at singular edges. Coordinates and displacements
agree to <2e−14 and <3e−19 mm respectively on G at order 9.

| G q9 subset | 66 count | 66 tensor RMS / traction RMS MPa | 54 count | 54 tensor RMS / traction RMS MPa |
|---|---:|---:|---:|---:|
| All original |1,119|4.230 / 3.408|1,145|31.372 / 24.185|
| Touching a cut wall |676|4.993 / 4.023|686|37.163 / 28.649|
| Touching a midpoint-classified reentrant edge |175|11.543 / 9.299|175|86.793 / 66.910|
| Other than reentrant |944|0.252 / 0.201|970|0.299 / 0.235|
| New internal |12,989|<1e−12 / <1e−12|13,282|<1e−12 / <1e−12|

Wall and reentrant sets overlap. New G tensor jumps peak below 5e−10 MPa
on both; M includes new C⁰ knots and peaks near 0.235 MPa there. No original
contact set meets the 1e−5 MPa maximum gate. The worst G pair on 66 is
502–517 (native C⁰). On 54 it is **10–564, native C¹**, at the added
1.079 µm strip. Its sampled maximum changes from 2,973.27 to 2,104.61 MPa
with quadrature order; do not interpret this as a physical concentration.
The 54 G native C⁰ subset alone peaks at 83.92 MPa. Releasing derivative
constraints and the narrow map coincide here; there is no isolation of
causality or proof of singular stiffness integrability. Convergence of
stress traces cannot be inferred from global energy.

## Replay from the repository

Linux, Python 3.12 with NumPy 2.4.4, SciPy 1.17.1 (`BSpline.insert_knot`
required), Matplotlib, and an external LP64 MKL installation with
`libmkl_rt.so.3` on the loader path or under `$MKLROOT/lib`. Use a fresh
output directory. Run from repository root in Bash; keep assertions enabled.

```bash
set -eu
export PYTHONUSERBASE="$(python3 -m site --user-base)"
export HOME="$(mktemp -d)"
reports="$PWD/docs/results"
unzip -q "$reports/atlas-global-fem/replay.zip" -d "$HOME"
b="$HOME/solidcraft-artifacts/mixed-sweep/independent-rails/isolated"
mkdir -p "$b"
gzip -dc "$reports/fitted-rational-ladder/bridge.final.data.gz" > "$b/bridge.final.data"
cd scripts/experiments/fitted_ladder
export PYTHONPATH="$PWD/../..:$PWD/..:$PWD/../wall_fem:$PWD"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
out="$HOME/results"; mkdir "$out"
python3 -m unittest -v test_ladder
python3 solve.py "$out/fields" bridge fan
python3 assess.py "$out" bridge fan
python3 graded.py "$out" bridge
python3 graded.py "$out" fan
python3 diagnostics.py "$out"
python3 plot.py "$out"
```

Compare `metrics.json` and `tips.png` under `$out`. Keys give atlas,
optional graded branch, level (0=N, 1=T, 2=L, 3=M, 4=G), then order.
Profile order is A0.5, A1, B0.5, B1; errors are fractions. Jump maxima are
tensor, traction, coordinate and displacement; RMS pairs are tensor and
traction. Subset worst indices are relative to that subset. `passed` is the
terminal conjunction at order 9. The P5 inputs and two charts are hash
checked. Both graded q9 profiles were also re-evaluated with archived inputs
in an isolated home using the computed fields, not a second factorization.
