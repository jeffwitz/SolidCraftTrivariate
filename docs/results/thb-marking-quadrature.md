# Does volume quadrature change where THB refines?

**Keep order six for these pilot decisions.** In all five states the marks
captured at least 48.8% of the other integration rule's squared indicator.
The selection target was 50%. The worst loss at equal mark count was
0.94 percentage points, below the frozen two-point limit. None of the
support or expansion checks triggered. The area-weighted tensor stress
change from q6 to q16 was below 0.56% on both tested grids.

[Protocol frozen in 86911d0b](thb-marking-quadrature-protocol.md) ·
[Crossed data](thb-marking-quadrature/crossed.json) ·
[Held-out data](thb-marking-quadrature/holdout.json) ·
[Replay at 948907d7](../../scripts/experiments/marking_quadrature/replay.py)

This closes the investigation at the specified stopping rule. The
[previous knot-split hypothesis](knot-split-quadrature.md) remains rejected
on both of its gates. Its experimental scripts are retained for independent
replay. Neither that split nor its exploratory cubic substitution was used
in the following comparison. The production integration and solver defaults
are unchanged.

The [fourfold panel supplement](thb-panel-check.md) subsequently
replayed these fields with 64 times the volume points and examined
whether a cheaper warning could identify individual switches.

## Why measure decisions separately?

A C¹ quadratic displacement has a continuous first derivative. Its second
derivatives can jump at the Cartesian knots. A sample assigned to the next
leaf can therefore affect equilibrium marking even when the assembled
strain energy barely changes. For each existing leaf we use the physical
solver's squared contribution

$$
e_K = h_K^2 \int_{K\cap\Omega}\|\operatorname{div}\sigma_h\|^2\,dx
    + h_K \int_{K\cap\Gamma_N}\|\sigma_h n - t\|^2\,dS .
$$

Here $h_K$ is the smallest side length. We vary only the volume rule.
We keep the same displacement and the entire traction term on the same
natural-boundary stations. The active solution's geometry and hierarchy
never change in this part of the test.

The [extension](../../scripts/experiments/physical_thb.py) uses the integral
of each nonnegative spline over the material divided by its full grid
integral. A basis function can cover several leaves. The strong threshold
of 0.001 applies to that ratio. A large isolated volume-fraction error
need not move that decision. We count active non-ghost coefficients and
strong coefficients separately. The strong count includes the paired
clamp layer. Only independent non-ghost strong coefficients contribute
three free displacement components each.

## What was compared

* The known crossed cut has 86 native parents, 622 certified charts and a
  13 × 21 × 13 initial grid. The three stored q6 displacement vectors
  reproduced the [published history](adaptive-grid.md), through the last
  proposed hierarchy leading to 80,469 free components. The last **marking**
  state has 58,797 free components.
* The hold-out is a new extruded L with a rounded circular opening, an
  oblique square hole and oblique traction. It has 9 parents, 38 charts
  and an 11 × 13 × 3 initial grid. Its first two q6 solutions were computed
  after the crossed check. Neither case contributes geometry constants
  to the solver.
* R uses the Rust order-12 panel rule. [S](../../scripts/experiments/marking_quadrature/control.py)
  independently reconstructs homogeneous Lagrange interpolants, evaluates
  derivatives, computes the determinant, fills a leaf lookup from disjoint
  boxes and reduces the 125 moments using NumPy and SciPy. It splits each
  parameter panel at 43%, 57% and 43% along the respective axes and uses
  order five on each subpanel. It shares the certified charts, panel
  endpoints and downstream mechanics. Both controls assign points to
  leaves. Common errors are possible. Agreement is a sensitivity check.
* The smallest set carrying half the total is selected in descending
  order. Ties use the original leaf order. Expansion includes neighboring
  supports, paired clamp layers and retained geometric bands.

## Decisions at fixed displacement

For each direction of comparison, score the selected set with the other
rule's weights. **Capture** is its fraction of total squared indicator.
**Loss** is the extra fraction that the best set of the same size could
have captured under those weights. Tied rankings can give different sets
with zero loss. The table gives minimum capture and maximum loss over
both directions and both controls. Splits count existing leaves actually
subdivided after closure, excluding previously refined regions.

| Case | Free DOFs | q6 marks | q6 splits | q6 capture | q6 loss (pp) | q10 capture | q10 loss (pp) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Crossed | 42,849 | 87 | 1,446 | 48.81% | 0.935 | 49.25% | 0.463 |
| Crossed | 51,720 | 171 | 1,265 | 49.53% | 0.058 | 49.87% | 0.027 |
| Crossed | 58,797 | 395 | 2,937 | 49.73% | 0.250 | 49.88% | 0.073 |
| L | 8,673 | 42 | 354 | 49.98% | 0.088 | 49.30% | 0.047 |
| L | 12,192 | 96 | 757 | 50.02% | 0.029 | 50.04% | 0.000 |

R versus S reached at least 49.31% capture and at most 0.095 pp loss
(required 48% and 1 pp). The trial limits were 47% and 2 pp. Neither
trial triggered a flag for support changes (0.5%) or changes in split
count (10%). The largest q6 split-count difference was about 3.01%. After closure, the q6 comparisons captured at least 65.26% of the
other rule's mass.

### Where the decisions differ

The following are symmetric differences in **counts**, comparing q6
with S. Relative L1 sums absolute changes in squared contributions and
divides by the total under S. It cannot cancel changes across leaves.

| Free DOFs at q6 | Free DOFs at S | Relative L1 | Active | Strong | Marked | Split |
|---:|---:|---:|---:|---:|---:|---:|
| 42,849 | 42,855 | 8.32% | 11 | 2 | 14 | 25 |
| 51,720 | 51,729 | 8.71% | 0 | 3 | 9 | 89 |
| 58,797 | 58,809 | 8.74% | 0 | 4 | 34 | 226 |
| 8,673 | 8,673 | 5.27% | 0 | 0 | 4 | 28 |
| 12,192 | 12,192 | 4.62% | 0 | 0 | 4 | 17 |

On the third crossed pilot, 226 split locations differ even though the
counts are 2,937 and 2,887. The strong sets differ by four scalar
coefficients. The small loss concerns **what fraction of the residual is
targeted**. It does not imply identical local errors or identical sequences
of future meshes. Only the q6 path was followed between states.

## Re-solving at identical free DOFs

On the last marking state of each case we froze the q6 extension and the
order-16 load. All three solves use the same material, hierarchy, boundary
conditions and set of independent coefficients. Relative L2 uses area weights
on 121,250 natural-surface stations for the crossed cut and 12,675 for the
L. Stress uses the full physical tensor with the Frobenius norm. Each
difference is relative to that case's q16 result.

| Case | Free DOFs | Order | Points | Volume (s) | Assembly + solve (s) | Energy (N mm) | Displacement | Stress |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Crossed | 58,797 | 6 | 16,052,688 | 1.80 | 23.76 | 1.884637852 | 0.00921% | 0.5492% |
| Crossed | 58,797 | 10 | 74,318,000 | 4.22 | 23.08 | 1.884697396 | 0.00218% | 0.1958% |
| Crossed | 58,797 | 16 | 304,406,528 | 14.26 | 21.04 | 1.884696407 | reference | reference |
| L | 12,192 | 6 | 3,738,096 | 0.31 | 1.76 | 0.098876773 | 0.02937% | 0.5596% |
| L | 12,192 | 10 | 17,306,000 | 0.83 | 1.81 | 0.098876300 | 0.00705% | 0.1092% |
| L | 12,192 | 16 | 70,885,376 | 3.26 | 1.80 | 0.098875932 | reference | reference |

All four stress checks pass the 2% sensitivity limit. Relative algebraic
residuals were below 1e-12. Neither integral accuracy nor pointwise
accuracy follows from that residual. See the [separate comparison with
995,340 free FEM components](adaptive-grid.md) for the later crossed grid.
No FEM data entered these decisions. No accuracy claim is made for a
sharp-edge peak, the held-out continuum solution or other geometries.

These are single observations on an Intel Core Ultra 5 228V, Python 3.12.3,
NumPy 2.4.4, SciPy 1.17.1 and separately installed LP64 MKL 2026.2.2
with three solver threads. Some repository checks ran concurrently.
The columns exclude common setup, loading, surface sampling and reporting.
They cannot establish a speed ratio. The full JSON also records integration
counts and times for both controls, plus boundary loading time per state.

## Reproduce

Use the repository root and a persistent work directory. The compact
JSON summaries contain the decisions and timings. There is no need to store
moment arrays, sparse matrices or a second set of displacements.

```bash
set -e
export A="$HOME/solidcraft-artifacts/thb-marking-replay"
export S="$PWD/scripts/experiments/marking_quadrature"
export PYTHONPATH="$PWD/scripts:$PWD/scripts/experiments"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export SCT_THB_DIRECT=mkl MKL_NUM_THREADS=3 MKL_THREADING_LAYER=GNU
export SCT_THB_STENCIL=rust SCT_THB_INTEGRATION=gauss
mkdir -p "$A/crossed" "$A/holdout"
unzip -oq docs/results/crossed-localization/inputs.zip -d "$A/crossed"
cargo build --offline --locked --release --example physical-grid-cells --lib
rustc --edition=2021 "$S/heldout.rs" -L dependency=target/release/deps \
  --extern solidcraft_trivariate=target/release/libsolidcraft_trivariate.rlib \
  -o "$A/build-holdout"
"$A/build-holdout" > "$A/holdout/feature.json"
python3 - "$A" <<'PY'
import json, sys
from pathlib import Path
root = Path(sys.argv[1])
job = json.loads((root / "crossed/job.json").read_text())
job["loads"][0]["vector_mpa"] = [0.35, -0.2, -1.0]
(root / "holdout/job.json").write_text(json.dumps(job, sort_keys=True) + "\n")
PY
python3 "$S/checks.py"
python3 "$S/replay.py" crossed "$A"
python3 "$S/replay.py" holdout "$A"
```

This replay regenerates the first three q6 fields. To use the original
archived pilots instead, append `--archived-pilots DIR` to the crossed
command. The driver checks their SHA256 digests, grid masks, counts,
energies and residual sums, and checks the final proposed hierarchy
against [the published field](adaptive-grid/result.json.gz). For a clean
replay, these checks on the numerical trajectory still apply, without
requiring byte-identical coefficients or times from a different machine.
Set `SCT_THB_DIRECT=scipy` if LP64 MKL is unavailable. The observed timings
above may change with that configuration.

## Integration checks

At 948907d7, `make check` and `make check-published-geometry` passed,
including 254 recipe replays. With `PYTHONPATH=scripts:scripts/experiments`
and one OpenBLAS thread, `python3 -m unittest discover -s tests -p FILE`
passed for `test_physical_grid.py` (6), `test_physical_default.py` (8) and
`test_physical_adapt.py` (6). The independent control self-checks an
affine box with a T-junction and a quadratic parametrization. The separate
checks above also exercise a rational map, a near tie, a missed feature
at equal total mass and independent support and expansion flags.
