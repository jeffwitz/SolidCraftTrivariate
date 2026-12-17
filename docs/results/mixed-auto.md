# Can the mixed atlas choose its own THB grid?

[Original protocol c3186b97](mixed-auto-protocol.md) ·
[Graded follow-up 00709b84](mixed-graded-protocol.md) ·
[Scores and controls](mixed-auto/metrics.json) ·
[Graded 65k field](mixed-auto/graded.json.gz) ·
[Implementation and scope](../capabilities/mixed-curvature-thb.md)

**One grid passed the lower-cost criterion. None passed the stricter
accuracy test.** On this rounded two-cut solid, Graded 65k needed
53,976 free components and 23.86 s for one solve. The earlier atlas
used 65,970 and 49.01 s. These are reductions of 18.2% and 51.3% on
these runs. The largest of the two relative von Mises profile errors
at 0.5 mm rose from 0.586% to 0.692%. The FEM has 995,340 free
components and took 105.78 s in its original study.

## What was automatic?

The [matched test](mixed-matched-five.md) kept the hierarchy fixed.
Here the mixed integration domain comes from the same sketch operations,
with 449 pieces and 24 partial joins. Each new Q2 C¹ immersed THB field
starts without the old masks. The solver gets no stress measurements,
reference mesh, tip coordinates or preferred side. The two cuts and the
previous results were already known.

1. Cancel interior depth intervals on each matching sweep trace.
   Signed curvature from the first two derivatives leaves 3,861
   samples on exposed concave lateral walls. The largest sampled
   curvature is 0.973 per mm.
2. Refine in the sweep and height directions. The original curvature
   policy covers every bend twice before testing angular change.
   Pilot reweights the bends by free-wall traction defects from
   a two-level solve. Graded tests angular change from the first
   level. The masks cover entire columns along depth.
3. Count all components after the clamp before deleting void and weak
   sites. An automatic threshold search fits this upper bound. The
   65k and 80k labels refer to this budget. The actual linear system
   is smaller. At 65k the graded run picked 0.12 and stopped at five
   levels. Reducing the depth cap from six to five reproduces the
   masks. At 80k the threshold fell to 0.0925 and a sixth level fit.
4. Integrate and solve on the retained field, then sample the two
   profiles and rasters independently. The single material, base clamp,
   end load and shared physical coefficients match the prior test.

![How the transverse cells follow the tips](../rtd/_static/atlas/auto-levels.png)

The white opening hides grid cells in void. The right column enlarges
the same physical region. The thin orange band is level five. The
burgundy band in the last row is level six. Neither changes the CAD.

## Direct profiles at 0.5 mm

Each pair lists planes A and B at Y = −19.4705 and −14 mm in that order. Each line contains 2,224 stations in material. Relative discrete norms use the archived whole-solid FEM. Peak motion is the distance between winning stations.

| Run | Free DOFs | Calculation (s) | von Mises L² (%) | Tensor L² (%) | Peak magnitude error (%) | Peak motion (mm) |
|---|---:|---:|---:|---:|---:|---:|
| FEM P2 with local P3 | 995,340 | 105.78 | Reference | Reference | Reference | Reference |
| Earlier atlas | 65,970 | 49.01 | 0.5002 / 0.5857 | 1.4155 / 1.1099 | 0.4672 / 0.4357 | 0.0000 / 0.0000 |
| Curvature 65k | 53,166 | 24.15 | 0.6199 / 0.6985 | 2.0002 / 1.7478 | 0.2750 / 0.4840 | 0.0000 / 0.2553 |
| Pilot 65k | 53,685 | 41.29 | 0.6137 / 0.6906 | 1.9837 / 1.7348 | 0.2463 / 0.4783 | 0.0000 / 0.2553 |
| Curvature 80k | 64,143 | 33.62 | 0.5000 / 0.5827 | 1.4614 / 1.1411 | 0.4542 / 0.5773 | 0.0527 / 0.0517 |
| Graded 65k | 53,976 | 23.86 | 0.5895 / 0.6923 | 1.6124 / 1.3704 | 0.4573 / 0.5022 | 0.0000 / 0.0517 |
| Graded 80k | 64,650 | 32.19 | 0.5828 / 0.6813 | 1.5820 / 1.3442 | 0.4503 / 0.4993 | 0.0000 / 0.0517 |

## Decisions and integration check

| Run | Depth | Uncut bound | Leaves | Base gates | Accuracy win | Cost win | Largest profile change q23 to q27 |
|---|---:|---:|---:|---|---|---|---:|
| Curvature 65k | 4 | 62,910 | 20,436 | Pass | Fail | Fail | 2.64e-13 |
| Pilot 65k | 4 | 63,630 | 20,631 | Pass | Fail | Fail | 2.64e-13 |
| Curvature 80k | 5 | 76,905 | 25,467 | Pass | Fail | Fail | 2.82e-13 |
| Graded 65k | 5 | 63,000 | 21,996 | Pass | Fail | Pass | 2.38e-13 |
| Graded 80k | 6 | 77,355 | 27,261 | Pass | Fail | Fail | 3.07e-13 |

## Other checks

The one-millimetre profile location on A remains diagnostic because the FEM reference still switches lobes. The section maxima include samples closer to the wall. They are distinct from the offset profile maxima.

| Run | 1 mm von Mises L² (%) | 1 mm peak error (%) | Raster peak (MPa) | Raster shift (mm) | Energy (N·mm) |
|---|---:|---:|---:|---:|---:|
| Curvature 65k | 0.5409 / 0.6903 | 0.6843 / 0.9054 | 15.1743 / 14.8329 | 0.2550 / 0.0000 | 1.88277693 |
| Pilot 65k | 0.5323 / 0.6877 | 0.6841 / 0.8809 | 15.1746 / 14.8329 | 0.2550 / 0.0000 | 1.88278607 |
| Curvature 80k | 0.4906 / 0.6512 | 0.6781 / 0.9152 | 15.1554 / 14.7962 | 0.0000 / 0.2550 | 1.88282369 |
| Graded 65k | 0.5975 / 0.7618 | 0.4876 / 0.6939 | 15.1522 / 14.7907 | 0.0000 / 0.2550 | 1.88167225 |
| Graded 80k | 0.5584 / 0.7376 | 0.4973 / 0.7052 | 15.1351 / 14.7734 | 0.0000 / 0.2550 | 1.88182341 |

## Work breakdown

| Run | Pilot incl. evaluation (s) | Final planning (s) | Final integration (s) | Final assembly and solve (s) | Final section stations | CLI wall time (s) |
|---|---:|---:|---:|---:|---:|---:|
| Curvature 65k | 0.00 | 0.11 | 2.10 | 21.84 | 88,596 | 27.29 |
| Pilot 65k | 16.62 | 0.15 | 2.07 | 22.35 | 88,596 | 44.47 |
| Curvature 80k | 0.00 | 0.11 | 3.05 | 30.35 | 159,367 | 36.88 |
| Graded 65k | 0.00 | 0.11 | 3.04 | 20.59 | 159,367 | 27.12 |
| Graded 80k | 0.00 | 0.34 | 4.73 | 26.97 | 296,194 | 35.51 |

The separate preparation check took 1.47 s for partial sections and
2.27 s for strips. The pilot used 42,849 free components before the
final solve. All runs used the same pressure and elastic constants.
Graded 65k had a relative algebraic residual of 8.80 × 10⁻¹⁴ and
relative force imbalance of 7.04 × 10⁻¹³.

## Reading the comparison

![Two planes with a common von Mises scale](../rtd/_static/atlas/auto-stress.png)

Each raster has 259,135 common samples. Two FEM points lie outside the
mixed plan. Both FEM raster peaks remain in the comparison. The crosses
mark sampled maxima close to the right tip. The profiles below follow
the wall at a fixed offset. At that offset the winning side switches on B.

![Zoom around each FEM peak and signed profile differences](../rtd/_static/atlas/auto-profiles.png)

The abscissa sums distances between consecutive stations with the
FEM peak at zero. The primary metrics use all stations, including
the other tip. The older curve uses the archived earlier field.

* Curvature 65k and Pilot 65k both missed the second peak station by
  0.2553 mm, beyond the 0.1 mm cost gate. The pilot slightly reduced
  both profile norms at a cost of 16.62 s. Curvature 65k also exceeded
  the 2% tensor limit on A.
* Curvature 80k gave the smallest profile norms of the new runs, slightly
  below the earlier norms. Its worst peak error rose to 0.5773% and
  both winning stations moved. It also saved too few components.
* Graded 65k kept both profile and peak errors below 1% and both
  tensor errors below 2%. The motion on B was 0.0517 mm. Both time and
  free components fell by more than 10%. Graded 80k slightly improved
  both norms but missed the component reduction. A sixth level alone
  does not establish a convergence rate.

These observations concern one geometry and load. A marker that ignores
flat regions and convex bending can miss concentrations caused by loads,
supports or other geometry. No conclusion follows about the maximum on
the actual surface, a global fitted U-spline space or an unseen part.

Calculation time starts at the parsed model. It includes curvature,
planning, integration, assembly and solution, with any preliminary solve
and wall sampling. CLI time additionally includes process startup, the
Rust strip reconstruction, parsing and output. Profile scoring and q27
checks ran separately. The earlier atlas used composite volume panels
at q16. The mixed method clips the transverse primitives and uses q23
on sweep or angle intervals. Its one-dimensional station count cannot
be compared directly to a three-dimensional point count. Timings
include this change of integration method. No claim about asymptotic
speed or faster geometry alone follows.

## Reproduction

Start from the [checked FEM archive](mixed-matched-five.md#time-and-replay).
The driver verifies the historical design and job digests, removes
the cached body and checks the partial and restored strip streams.
Both have SHA-256
`7be98e34d1b8690d89e377b97a0fbbacc49466c5d50d6930f11617cd111815a8`.
No earlier displacement or mask enters the construction or the solve.
All candidate calculations precede the P5 field comparison.
The final integrations are repeated at order 27 with the same masks,
recomputing the small-support extension and checking its digest. The
calculation times above belong to the initial q23 runs only.

The first three solves ran at f5b1ffd2, following protocol c3186b97.
The two graded solves, integration checks and scoring ran at 4f32116b
after protocol 00709b84. The initial geometric counts and energies
were known when freezing the follow-up. Both sections were known
from previous work. B was reserved for checking transfer after the
scoring code was committed. Neither plane is an unseen part.

Use Python 3.12 with NumPy 2.4.4, SciPy 1.17.1, SymPy, Matplotlib
and the existing MKL environment. The recorded comparison reused
the archived tensor from the previous study. Regenerate it, if needed,
as documented there. The FEM is read only in the scoring and plotting
phases. Use a fresh output directory.

```bash
set -e
export FEM="$HOME/solidcraft-artifacts/peak-check"
export OUT="$HOME/solidcraft-artifacts/mixed-sweep/auto-replay"
export CARGO_TARGET_DIR="$HOME/.cache/solidcraft-trivariate/mixed-sweep"
export CARGO_PROFILE_RELEASE_CODEGEN_UNITS=256 CARGO_PROFILE_RELEASE_INCREMENTAL=true
mkdir -p "$OUT"
R="$PWD/tests/references"
S="$PWD/scripts/experiments/crossed_localization"
export PYTHONPATH="$R:$PWD/scripts:$PWD/scripts/experiments"
export MKLROOT="$FEM/.venv" MKL_THREADING_LAYER=GNU
export LD_LIBRARY_PATH="$MKLROOT/lib:${LD_LIBRARY_PATH:-}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=3 OMP_NUM_THREADS=3
export SCT_THB_THREADS=3 SCT_THB_DIRECT=mkl SCT_THB_STENCIL=rust RAYON_NUM_THREADS=4
export SCT_THB_MOMENTS=rust SCT_THB_INTEGRATION=gauss
cargo build --locked --offline --release --example physical-grid-cells --example mixed_moments
B="$CARGO_TARGET_DIR/release/examples"
python3 "$R/automatic_compare.py" "$OUT" "$B" build
python3 "$R/automatic_compare.py" "$OUT" "$B" solve
python3 "$R/automatic_compare.py" "$OUT" "$B" replay
(cd "$FEM" && PYTHONPATH="$S:$PYTHONPATH" .venv/bin/python3 "$R/mixed_fem_tensor.py" "$OUT/tensor.npz")
python3 "$R/automatic_compare.py" "$OUT" "$B" score --fem "$FEM"
python3 "$R/plot_automatic.py" "$FEM" "$OUT"
```
