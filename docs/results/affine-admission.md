# Does a fixed rational denominator restore affine completeness?

[Protocol](affine-admission-protocol.md) committed at f1fdda0d.
This is a local necessary gate before changing the solver or FieldCraft.

For a span with homogeneous control polynomials (X,Y,Z,W), write
the physical point as x = (X,Y,Z)/W. An arbitrary affine scalar field
a + b·x has numerator aW + b·(X,Y,Z). Testing translation and the three
coordinate fields spans every such numerator. A vector displacement just
uses three choices of coefficients, including infinitesimal rotations.

For a fixed denominator W, all four polynomials must belong to Q2.
A high stored degree alone cannot decide this because a low-degree
polynomial can be degree elevated. On a degree n Bernstein line the
third derivative has coefficients n(n−1)(n−2) times the third forward
differences of the line. Tensor basis independence makes this exact
in each direction. Restriction to any nonempty subinterval preserves
a genuine higher degree. Subdividing or changing quadrature cannot
restore the missing function at a finite level.

The test checks integer controls on certified source spans. For each
blocked body a second calculation evaluates the first offending
coefficient polynomial at n+1 equally spaced exact rational arguments.
A quadratic sequence would have zero third differences. An interior
control line is a coefficient of the transverse basis, not necessarily
a physical edge. Degenerate Jacobians are never inverted in this test.

## Failed gate on native geometry

| Replayed history | Certified source cells | Failing local Q2/W test |
|---|---:|---:|
| Compact sharp pocket | 9 | 0 |
| Compact pocket with opening fillet | 13 | 4 of the five edge cells |
| Off-centre regular construction | certification refused | unavailable |

The initial primary run stopped at the regular fixture with
`sector proof requires nonnegative coefficients`. The follow-up retained
that failure, continued the other histories, and separately checked the
source nets of the regular case. Those nets pass degree inclusion alone.
The earlier regular pocket solve used a different preparation path.
A certificate refusal proves neither a fold nor infinite stiffness.

On the first axial line of parent `patch0_layer0.pocket-a.s0`, degrees
(4,2,3), the cubic Bernstein ordinates of Z are 9450, 9500, 12700, 19200.
Those of W are 1200, 1200, 1600, 2400. Thus W = 1200(1+t²),
z = Z/W = 63/8 + t/8 and the third difference of Z is 150.
Even this straight physical line breaks a fixed-denominator Q2 field.
For unit axial strain, interpolate Z at 0, 1/2, 1 and divide by W.
At t = 1/4 the exact point has z = 253/32 mm. The interpolated displacement
minus z equals −150 t(t−1/2)(t−1)/W(t) = −3/544 mm.
This exact rational regression tests a prescribed field, not a loaded
part. A draft expected value had a factor-of-two arithmetic error.
The explicit product and independent tensor evaluation agree as printed.

The held-out direct edits returned six CAD refusals and 36 accepted
bodies, all with at least one failing source cell. Counts below are
pooled over those bodies. The split is by source classification, not
an assertion that a singularity caused the mismatch.

| Class | Cells | Failing inclusion |
|---|---:|---:|
| Regular | 640 | 12 |
| Simple edges | 270 | 188 |
| Simple vertex | 62 | 62 |
| Sectors | 57 | 57 |

The 250 paired controls (50 transforms of five kinds) passed local degree inclusion and supply regular, edge, vertex and both pole classes
with Q2 geometry. Neither pole class was observed on the held-out
fillets. No global patch solve on a native fillet with poles is claimed.

## Consequence for the public field

Keep the existing public settings and label the shaft study experimental.
For degree-matched rational fields, the control displacement a + b·P_i
on physical control point P_i reproduces the affine function by rational
partition of unity. This is a local construction. It still needs compatible
trace spaces, the correct pole constraints and integration, and the same
field in visualisation. An alternative is an explicitly affine-complete
enrichment. Do not silently substitute either in saved studies. This
failure concerns Q2 with a fixed native denominator. It does not imply
all curved charts fail polynomial reproduction or all rational spaces fail.

Run from the root with a locked toolchain environment.

```sh
cargo test --locked --profile iter --lib fixed_denominator_affine_controls
cargo test --locked --profile iter --test affine_admission -- --include-ignored --nocapture
```

Passing these regression tests reproduces the obstruction. The gate
for changing the solver default remains **failed**.

## Shaft energy diagnostic

From the [archived combined runs](shaft-weights.json), the signed bias
is U_h/U − 1. In exact conforming Galerkin elasticity with identical
geometry, homogeneous essential data, load and integration, orthogonality
gives a(e,e) = 2(U − U_h). Thus the square root of the deficit gives
the relative energy norm. For finite quadrature and iterative solves
this is conditional. The residual alone does not bound quadrature error.
See the [tutorial](../rtd/tutorials/shaft.rst) for the six pairs.
The faceted meshes have different domains and applied torque.

Run from the repository root to reproduce the percentages.

```sh
python3 - <<'PYTHON'
import json, math
from pathlib import Path
for name, data in json.loads(Path("docs/results/shaft-weights.json").read_text()).items():
    if name != "interpolation":
        print(name, *(100 * math.sqrt(-data[k]["energy_bias"]) for k in ("original", "w")))
PYTHON
```
