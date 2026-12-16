# THB marking with four times as many panels per axis

[Protocol frozen at 9d16df2d](thb-panel-check-protocol.md) ·
[Implementation at d89d6307](../../scripts/experiments/marking_quadrature/panels.py) ·
[Previous fixed-field comparison](thb-marking-quadrature.md)

## Result

**Keep the existing q6 pilot (P).** We compared it with the same q6 rule on
four subpanels per direction (F). Every pair clears the frozen mass and
membership gates before and after the support expansion. The lowest
bidirectional retention is 91.95% before expansion and 94.64% after it
(90% required). A different subset of leaves is selected in every state.
The smallest capture is 49.73% of the other rule's total and the largest
equal-count loss is 0.208 percentage points rounded up (limits 47% and
2 points). No support or split-count flag fired. The U control S versus
F also passes with 50.29% or more captured and 0.022 pp loss or less.

[Crossed cut, 86 parents](thb-panel-check/crossed-panels.json) ·
[L, 9 parents](thb-panel-check/holdout-panels.json) ·
[Fresh U, 10 parents](thb-panel-check/u-panels.json)

## Why a volume fraction is insufficient

Each Q2 displacement component is polynomial on a physical leaf. For
homogeneous elasticity, write $c_{i,a}$ for the local coefficients of
component $i$ of the stress divergence in unit leaf coordinates $t$.
For a fixed field and fixed boundary probes, only the volume part varies.

$$
\Delta e_K = h_K^2 \sum_{i,a,b} c_{i,a} c_{i,b}\,\Delta M_{K,a+b},
\qquad M_{K,d}=\int_{K\cap\Omega} t^d\,dx .
$$

Here $e_K$ is the **squared** equilibrium contribution. A single relative
volume error describes only the constant-integrand case. For a varying
residual the whole moment vector matters. The traction term can also
dominate. Small cut fractions alone cannot rank the risk of a changed mark.

[Divi et al. (2020)](https://doi.org/10.1016/j.camwa.2020.03.026) use
Strang's lemma to study the effect of integration error on a discrete
solution. [Divi et al. (2022)](https://doi.org/10.1093/jom/ufac015)
study residual-driven THB adaptation for stabilized immersed Laplace
and Stokes problems. The following test concerns a fixed displacement
in three-dimensional elasticity. No theorem from those papers bounds
these empirical intervals.

## What changes between the two runs

P is the current pilot rule, six Gauss points per parameter direction
per chart panel. F subdivides each original panel into four equal parts
**in each direction**, retaining six points on each part. That multiplies
the volume sample count by 64. Every state uses precisely one displacement
vector, one hierarchy and one set of surface contributions. None of the
other rules feeds the next pilot. No order-24 rule or knot-split code is
involved.

For each rule normalize by its own total, $w_K=e_K/\sum_J e_J$.
Sort descending with stable index ties. Take the smallest prefix carrying
at least half the total. The cutoff is the weight of the last selected
leaf. It moves with the quadrature. Flag a leaf if the closed interval
between its two weights intersects the interval between the two cutoffs.
Every change of membership must be in this band, including ties.
This follows directly from crossing the two rankings. It does not imply
a rigorous error enclosure or predict the true cutoff.

F remains a numerical comparator. Both rules assign their integration
points to leaves and can have correlated errors. The fresh U also uses
the [independent numerical control S](thb-marking-quadrature.md#what-was-compared).

## Marking and closure

The table lists free vector components in the fixed field. The next
columns give the two numbers of marked leaves and their intersection.
Retention is the intersection divided by the larger set size. Loss is
the worst direction at equal mark count, as defined in the first
protocol. The final column compares the sets actually subdivided after
the full support, geometry band and clamp closure.

| Case | DOFs | P | F | Common | Retained | Loss (pp) | Split retention |
|---|---:|---:|---:|---:|---:|---:|---:|
| Crossed | 42,849 | 87 | 86 | 80 | 91.95% | 0.2073 | 98.89% |
| Crossed | 51,720 | 171 | 170 | 166 | 97.08% | 0.0380 | 95.34% |
| Crossed | 58,797 | 395 | 394 | 383 | 96.96% | 0.1163 | 96.66% |
| L | 8,673 | 42 | 42 | 41 | 97.62% | 0.0622 | 99.44% |
| L | 12,192 | 96 | 96 | 94 | 97.92% | 0.0242 | 99.21% |
| U | 10,227 | 52 | 52 | 51 | 98.08% | 0.0134 | 94.64% |

The strong-support **diagnostic** for F gives 42,849, 51,723 and 58,803
free components on the crossed hierarchy, and unchanged counts on L and
U. We never re-solve with those alternative supports. No comparison to
FEM can distinguish P and F on these frozen displacement vectors. The
[previous matched-space stress check](thb-marking-quadrature.md#re-solving-at-identical-free-dofs)
changed the volume order during the solve. That is a different question.
The [995,340-DOF FEM comparison](adaptive-grid.md) remains limited to
the specific grids and sections reported there.

## Does the cheap screen work?

For an operational warning we cannot use F to choose where to compute
F. Instead we applied the same interval test to q4 and q6. We replaced
only the flagged contributions by their q10 values, renormalized all
weights and repeated selection and closure. Full q10 integrals supplied
the replacements offline. The screen does not use any F value. The
unchanged support diagnostics in the screen row belong to P.

| Case | DOFs | Leaves | P/F band | q4/P band | Switches found | Mark differences P → screened | Split differences P → screened |
|---|---:|---:|---:|---:|---:|---:|---:|
| Crossed | 42,849 | 15,756 | 14 | 23 | 12/13 | 13 → 7 | 19 → 12 |
| Crossed | 51,720 | 20,094 | 10 | 30 | 5/9 | 9 → 4 | 77 → 34 |
| Crossed | 58,797 | 24,657 | 30 | 50 | 15/23 | 23 → 23 | 144 → 129 |
| L | 8,673 | 2,844 | 4 | 10 | 1/2 | 2 → 4 | 2 → 28 |
| L | 12,192 | 5,322 | 6 | 10 | 3/4 | 4 → 2 | 8 → 9 |
| U | 10,227 | 2,619 | 4 | 3 | 2/2 | 2 → 0 | 22 → 0 |

Differences are symmetric set differences with respect to F. The
retrospective band contained every switch by construction. The prospective
screen found 38 of the 53 switches over these states. It recovered the
full F decision on the U, yet increased split differences from 2 to 28
on the first L. Full q10 also increased those differences to 26 there.
Small ranking changes can move a whole support neighborhood.

The screen and full q10 clear the mass and retention gates, but the
screen fails its separate no-regression condition. P already passes.
By the stopping rule there is no local quadrature implementation to
promote. This comparison cannot certify individual leaf residuals, a
peak stress, or the later trajectory of a different adaptive strategy.

## Integration cost

Observed wall seconds for volume moments including panel preparation
and helper communication, on the same host as the first check. The
times exclude common setup, loading, marking and the pilot solves.

| Case | DOFs | P seconds | F seconds | F volume points |
|---|---:|---:|---:|---:|
| Crossed | 42,849 | 1.38 | 18.56 | 431,253,504 |
| Crossed | 51,720 | 1.43 | 27.91 | 640,424,448 |
| Crossed | 58,797 | 1.69 | 43.07 | 1,027,372,032 |
| L | 8,673 | 0.28 | 3.54 | 78,575,616 |
| L | 12,192 | 0.31 | 10.42 | 239,238,144 |
| U | 10,227 | 0.22 | 2.67 | 60,880,896 |

## Reproduce

Run the following from the repository root with the same Python environment
as the [first check](thb-marking-quadrature.md#reproduce). The L generator
still produces byte-identical input without arguments. The **u** option
generates the fresh control. During CAD preflight the optional **u-round**
variant with a 0.4 mm top fillet on the circular hole failed with
`native_cap_cell_folds`. That geometry failure is retained separately from
these mechanics results. No radius was fitted to the outcome.

```bash
set -e
export A="$HOME/solidcraft-artifacts/thb-panel-replay"
export S="$PWD/scripts/experiments/marking_quadrature"
export PYTHONPATH="$PWD/scripts:$PWD/scripts/experiments"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export SCT_THB_DIRECT=mkl MKL_NUM_THREADS=3 MKL_THREADING_LAYER=GNU
export SCT_THB_STENCIL=rust SCT_THB_INTEGRATION=gauss
mkdir -p "$A/crossed" "$A/holdout" "$A/u"
unzip -oq docs/results/crossed-localization/inputs.zip feature.json job.json -d "$A/crossed"
cargo build --offline --locked --release --example physical-grid-cells --lib
rustc --edition=2021 "$S/heldout.rs" -L dependency=target/release/deps \
  --extern solidcraft_trivariate=target/release/libsolidcraft_trivariate.rlib \
  -o "$A/build-holdout"
"$A/build-holdout" > "$A/holdout/feature.json"
"$A/build-holdout" u > "$A/u/feature.json"
python3 - "$A" <<'PY'
import json, sys
from pathlib import Path
root = Path(sys.argv[1])
job = json.loads((root / "crossed/job.json").read_text())
for name, load in [("holdout", [0.35, -0.2, -1.0]), ("u", [-0.5, 0.6, -0.75])]:
    job["loads"][0]["vector_mpa"] = load
    (root / name / "job.json").write_text(json.dumps(job, sort_keys=True) + "\n")
PY
python3 "$S/checks.py"
python3 "$S/panels.py" "$A"
```

As in the first check, the recorded run used `--archived-pilots DIR`
for the three crossed fields. Omitting that option regenerates them.
The other fields are always computed. Use `SCT_THB_DIRECT=scipy` when
the optional LP64 MKL library is unavailable. The JSON files preserve
all rule counts, paired metrics and volume timings. Timings are single
observations with concurrent repository checks, without a speed claim.

The experiment at d89d6307 passed `make check` and
`make check-published-geometry` (254/254 recipe replays). The eight
standalone checks cover numerical controls, the mapped composite rule,
selection under ties, moving cutoffs and two-sided retention.
