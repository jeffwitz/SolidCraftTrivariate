# One fitted side collar on the complete rounded crossed part

[Protocol](collar-crossed-fem-protocol.md) `9cbe4c53` · [Implementation](../../scripts/experiments/collar_fem)
`e062bcb5` · [Four runs](collar-crossed-fem/metrics.json) · [Raw VM station arrays](collar-crossed-fem/curves.npz)

**Failure, not a qualified solve.** Correct end on both primary profiles,
but the B peak is displaced by 1.013 mm. B profile errors, energy, jumps,
tie gaps and coupling sensitivity fail. No production change. This is a
single previously published part, not a new held-out geometry. The code
was frozen before evaluating either P5 line. Both are known controls.

![Station values at both tips](collar-crossed-fem/tips.png)

## What was actually compared

The complete clamped part has a through spline cut, a transverse blind
spline cut and the outer top round. E = 70,000 MPa, ν = 0.33, downward
1 MPa on the horizontal top. Independent archived P5 has 995,340 free
components, volume 166928.958 mm³, loaded area 3066.957 mm², energy
1.89434086 N mm. All 8,896 evaluation points are inverted inside the new
side strip; maximum station discrepancy below 2e−13 mm. No traction or
displacement was imported from P5. No averaging or extrapolation.

- Start at the [rounded bridge](fitted-rational-ladder.md), not the thin
  transition fan. Extract **all** working controls from the rational
  columns. On the first strip verify affine depth, stationary XZ section
  and polynomial opening rails. Remove 82 boxes covering Y = −25 to
  −13.287037 mm, below Z = 48 mm; keep 472 charts with the crossing, blind
  end, prisms and upper fillet. The strip spans the entire stock width.
- Rebuild **only the side strip** using the [collar](../capabilities/wall-collar.md)
  on the 62 exact restrictions of the bridge's **already approximated**
  side contour. The distinct original sketch and the fit must not be glued
  as if identical. This is not the three isolated patch tests. Unit angular
  intervals can have unequal endpoint speeds: where positive proportional
  tangents allow, use their exact length ratio for the shared endpoint and
  flatten the derivative of the direction field at a speed change. Preserve
  the wall, recheck all closed-cube determinants. Five wall joins remain
  value-only: three sketch joins and the two fitted projection ends. The
  latter are not physical corners of the original sketch.
- Refine radial and depth directions by simple knots. An inserted pole mixing
  incompatible wall and rim speeds does not inherit either derivative tie.
  Check every control against direct knot insertion. During development the
  coarse run completed before this mixed-row safeguard was added; there are
  no mixed poles on that level. No fine field without the guard was used.
  The 1,488 refined collar cells are coupled to 1,223 retained working cells.
- Couple 82 rear and 41 cap parent contacts with nonmatching traces. Use
  retained-face quadrature and invert the other map. Add a spring energy
  `factor E/(2 depth) ∫ |u_front − u_retained|² dS`. This is a displacement
  penalty only, not consistent Nitsche, not a welded conforming space and
  not immersion. The integrals are not split at every opposing knot. The
  finite penalty adds compliance; large factors can also constrain the two
  trace spaces excessively. Half-work includes this energy. The primary
  1.861846 comprises 1.859452 bulk + 0.002394 springs, in N mm.

## Outcomes

VM errors in percent, relative discrete L² on the two 0.5 mm lines. The
old ladder rows use the same fitted solid; the immersed reference uses
the different rounded fan. Costs, spaces and quadratures are not matched.

| Space | Free | Half-work (N mm) | Energy error % | A | B |
|---|---:|---:|---:|---:|---:|
| Bridge long strips, no collar | 79,344 | 1.864037 | −1.60 | 14.66 | 15.16 |
| Bridge graded, no collar | 189,456 | 1.88791 | −0.34 | 6.53 | 6.61 |
| Collar coarse q6/14 ×500 | 56,148 | 1.659592 | −12.39 | 25.18 | 29.27 |
| Collar fine q6/14 ×500 | 93,612 | 1.862650 | −1.67 | 3.62 | 6.06 |
| **Collar fine q9/20 ×500** | **93,612** | **1.861846** | **−1.72** | **3.69** | **6.18** |
| Collar fine q9/20 ×5000 | 93,612 | 1.852577 | −2.20 | 4.50 | 11.98 |
| [Immersed THB fan](atlas-global-fem.md) | 54,114 | 1.881652 | −0.67 | 0.60 | 0.70 |

Primary solve: 166928.423 mm³, 3066.939 mm²; free residual 4.14e−12,
relative reaction imbalance 8.97e−13. All runs pass those checks.

| Line | VM % | Tensor % | P5 → fitted peak MPa | Peak error % | Station distance mm |
|---|---:|---:|---|---:|---:|
| A 0.5 | 3.69 | 5.71 | 6.593 → 6.467 | 1.91 | 0.053 right |
| B 0.5 | 6.18 | 10.27 | 6.472 → 6.375 | 1.49 | 1.013 left |
| A 1 | 3.21 | 5.49 | 4.969 → 4.942 | 0.53 | 2.757 unresolved reference |
| B 1 | 5.51 | 10.25 | 4.801 → 4.825 | 0.51 | 0.212 left |

The 0.5 mm B station moves from P5 (−9.711, −14, 33.270) to
(−9.995, −14, 32.298) mm. The coarser solve still picks the right end
instead of the left. Comparing q6/14 and q9/20 at ×500 changes energy
by 0.0432% and VM by at most 1.423% (passes). Increasing the tie by a
factor ten changes energy by 0.498% and B 0.5 mm VM by 7.31% (fails).
B is 0.713 mm from the rear tie versus 6.183 mm for A. Proximity suggests
a diagnostic, not a causal isolation of penalty, map and space errors.

### Independent one-sided checks, primary solve

Maxima in MPa at interior 4×4 face samples, not continuous bounds. RMS
in the JSON is area-weighted. On nonmatching ties the JSON fragment
count groups quadrature points by chart pair, not by parent contact.

| Contact | Tensor | Traction |
|---|---:|---:|
| Collar smooth inner angular | 8.13e−11 | 6.39e−11 |
| Collar radial | 2.23e−12 | 1.68e−12 |
| Collar depth | 1.33e−12 | 5.16e−13 |
| Fitted extrema in first layer | 3.57 | 2.93 |
| Sketch joins in first layer | 1.45 | 1.19 |
| Outer angular | 2.98 | 2.21 |
| Rear tie | 6.61 | 1.97 |
| Cap tie | 3.12 | 2.56 |
| Original retained seams | 239.58 | 189.38 |
| New retained knots | 5.10e−12 | 2.12e−12 |

Worst retained pair: 101–115, X = −9.49499 mm, starting at the rear plane
and aligned with the left projected tip. A jump is not a physical peak.
The two primary displacement gaps are 8.43e−6 and 2.26e−6 mm (largest
component); both exceed 1e−7. At ×5000 the rear gap falls to 4.28e−6 mm
but the B error increases. Do not select a penalty by tuning to P5.
No claim of singular stiffness qualification, convergence or stress maxima.
Next separate the trace-coupling error from the retained-tip error, e.g.
by a consistent nonmatching formulation on the same two subdomains before
changing their geometry. Retain the immersed control and the failed gates.

## Reproduction

Repository root, Python 3.12 with NumPy, SciPy, Matplotlib, and the same
LP64 MKL runtime as the ladder. Set `MKLROOT` to its prefix if necessary.
Use a fresh output directory (the solver skips existing fields).

```bash
set -eu
export PYTHONUSERBASE="$(/usr/bin/python3 -m site --user-base)"
export MKLROOT="${MKLROOT:-$HOME/.local/share/solidcraft-trivariate/mkl}"
export LD_LIBRARY_PATH="$MKLROOT:${LD_LIBRARY_PATH:-}"
export HOME="$(mktemp -d)"
reports="$PWD/docs/results"
unzip -q "$reports/atlas-global-fem/replay.zip" -d "$HOME"
b="$HOME/solidcraft-artifacts/mixed-sweep/independent-rails/isolated"
mkdir -p "$b"
gzip -dc "$reports/fitted-rational-ladder/bridge.final.data.gz" > "$b/bridge.final.data"
cd scripts/experiments/collar_fem
export PYTHONPATH=../../:..:../wall_fem:../fitted_ladder
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
out="$HOME/results"
/usr/bin/python3 -m unittest -v test_cross test_ladder
/usr/bin/python3 experiment.py "$out"
/usr/bin/python3 assess_collar.py "$out"
/usr/bin/python3 plot_collar.py "$out"
```

Seven targeted tests passed on `e062bcb5`, including an imposed relative
translation with known penalty, affine cancellation, geometry transfer,
void rejection and non-affine seam controls. No production integration.
