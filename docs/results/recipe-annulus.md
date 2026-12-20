# J1 — single-opening stock, fully swept from two sketch cycles

**Pass for the frozen through-removal class.** [Protocol](recipe-annulus-protocol.md)
`2c77d968` · [constructor](../../src/analysis_annulus.rs) `7b19ffb2` ·
[readback](../../scripts/experiments/recipe_hex/annulus.py) `f65fd711` ·
[proof](../capabilities/analysis-annulus.md) · [all scores](recipe-annulus/checks.json).
This is the complete circular benchmark C1 and **only the initial extrusion
with its through opening** of C5. No second cut, rounding or bevel. No reuse
of a fitted wall, station list, stored volume, STEP or tessellated mesh.

![Cap meshes and extrusions evaluated from the emitted control nets](recipe-annulus/sweeps.png)

## What the mesh contains

| Case | Angular sectors | Hexes | Paired faces | Exterior faces | κ₂ upper¹ | Largest sampled κ₂ | Smallest sampled scaled det |
|---|---:|---:|---:|---:|---:|---:|---:|
| [Circle](recipe-annulus/circle.jsonl) | 8 | 64 | 144 | 96 | 13.177 | 7.236 | 0.6757 |
| [Through spline](recipe-annulus/through.jsonl) | 9 | 72 | 162 | 108 | 29.644 | 8.195 | 0.4961 |
| Each of 12 reserved offset ellipses (worst across the set) | 8 | 64 | 144 | 96 | 26.257 | 8.398 | 0.4843 |

¹ Rounded up from the exact per-element squared bounds. Every closed unit
cube passed strict positive weight and determinant and κ₂ ≤ 50, with one
proof leaf per element; no proof subdivision was needed here. Samples on a
5 × 5 × 5 grid are diagnostic vetoes, **not** the proof. No extraordinary
interior edges or hanging nodes in any returned structured annulus.

All recorded nets have degree **(2,4,2)** in radial, angular, axial order.
This stores a common denominator for the two walls and equal end weights
at every spoke. It is not a Q2 interpolation of a circle. The angular
subintervals are halves of the four conics or thirds of the three spline
charts, not new design vertices. The intermediate front at radial fraction
1/4 is a sizing guide, not a metric offset. There are four axial intervals.
No claim that these layers resolve mechanical boundary layers optimally.

**Face map** (indices `cell = [r,i,j]`, zero based): match the high face
of one cell to the low face of its next neighbour without tangent swaps or
reversals. Only `i` wraps. The induced boundary orientations oppose. All
homogeneous coefficients agree, including at the wrap. At each angular
join (64 or 72 faces), credit C⁰ only. The radial break (32 or 36 faces)
and axial cuts (48 or 54 faces) are analytic restrictions of the same map
after restoring their interval lengths. This gives geometric lower bounds,
not physical C¹ shape functions. The two cap planes belong to stock; the
outside follows `outer` and its interval; the bore follows `inner` with its
oriented interval, clock and original chart. Scope names by operation.

## Independent checks

The oracle read the 3D controls, proved that the wall restrictions match
the quantized source by polynomial identities, verified interval coverage,
checked the axial progression and all incident face pairs. The coverage
argument is winding number plus local orientation in section, then a
product with the full height. For the circle the volume is exactly
`4608 − 128π` mm³. For the spline the independent Green integral gives
`46726473315 / 262144` mm³. Across all 14 cases the numerical volume
from order-12 tensor Gauss agreed with the respective reference to within
1.30e−15 relative (gate 1e−9). This is a numerical cross-check, not a
rational identity for all volumes. Repeated Rust runs gave identical bytes.

Transformed copies of all named and reserved inputs reproduce the nets,
identities and bounds under rotation, translation and uniform scaling.
The diagnostic refuses an added operation or a partial-depth opening with
no output. The Rust suite also checks 50 seeded circular sweeps and copies,
a reversed protected curve, invalid weights, contact and budget refusals.

**Boundary of the result.** The analysis geometry is valid for this class;
its maps are regular; the field is unqualified. The nine-sector ring is
fine for a through hole. A quadrilateral filling of a blind bottom requires
an even boundary count (`4F = 2E_internal + E_boundary`), so one cannot just
cap that particular ring. Nor does an annular extrusion solve the crossing
of two distinct sweeps. [J2, then J3](../capabilities/recipe-hex.md) remain
separate gates. The failed historical partition tests are unchanged.

## Replay

```sh
cargo test --locked --offline --release --test analysis_annulus --test analysis_rails
cargo build --locked --offline --release --example recipe_annulus --example recipe_rails
export OPENBLAS_NUM_THREADS=1
/usr/bin/python3 scripts/experiments/recipe_hex/annulus.py
/usr/bin/python3 scripts/experiments/recipe_hex/motions.py
/usr/bin/python3 scripts/experiments/recipe_hex/view.py
git diff --exit-code -- docs/results/recipe-annulus/{circle,through}.jsonl
```

Python requires NumPy and, only for the illustration, Matplotlib. The
JSONL diagnostics are not a supported exchange format. Compare the net
hashes, not the last digits of floating-point diagnostics or PNG bytes.

Validation: `make check` and `make check-published-geometry` passed on
J0 code `cc3f2848` and J1 code `f65fd711` (255/255 replayed on each).
These audit the integrated kernel and the **existing** published assets;
the new offline nets are covered by the separate readbacks above.
