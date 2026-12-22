# Observation ledger · station solids

[One-page result](../general-sweeps.md) · [Frozen protocol](../../plans/2026-12-22-general-sweeps.md) · [Native recipe contract](../../capabilities/station-recipes.md)

## Rebuild the four illustrations

Run in the repository root with the review stack checked out. These inputs
are independent examples, **not** reserved draws. A `.model.json` is the
replayable `native_feature_v1` sidecar, not another input recipe. The STEP
comes from the reopened sidecar, not from a CAD construction or a mesh.

```bash
cargo build --release --locked --offline
cli=target/release/solidcraft-trivariate
d=docs/results/general-sweeps
out=$(mktemp -d)
for name in tube square-round three-levels plate; do
  "$cli" compile-station-solid "$d/$name.recipe.json" "$out/$name.model.json" || exit 1
  cmp "$d/$name.model.json" "$out/$name.model.json" || exit 1
  "$cli" audit-native-feature "$out/$name.model.json" "$out/$name.step" || exit 1
done
make check-published-geometry
node "$d/offline.mjs" "$out/gallery"
echo "Open file://$out/gallery/index.html"
```

The gallery needs no server once packaged. Drag the body or use arrow keys,
choose parent, knot-span or surface shading, and move **w** to reslice the
actual trivariates. This is the station parameter, **not** the fraction of
arc length. Colours cycle; hover for the parent ID. The display tessellation
has no role in certification. The four native models and four exports are
included in `scripts/check_reference_geometry.py`; only the STEP header
timestamp is excluded from byte comparison.

| Model | Parents | Nonempty spans | Intervals | Volume from STEP (mm³) |
|---|---:|---:|---:|---:|
| [Spatial tube](tube.model.json) | 6 | 518 | 7 | 58303.616520 |
| [Square to circle](square-round.model.json) | 5 | 5 | 1 | 40800.351241 |
| [Three parallel levels](three-levels.model.json) | 4 | 8 | 2 | 26024.800148 |
| [Plate with mixed holes](plate.model.json) | 97 | 582 | 1 | 53855.717719 |

All four record exact geometry on the quantized input, positive Jacobians
on closed spans, certified κ₂ ≤ 50 and deferred analysis. OCCT accepted each
as one solid with one shell. To reproduce the posters with Google Chrome,
serve the repository's `docs` folder on localhost and capture the same viewer
at 1200 × 820 (fonts and rasterization depend on the machine):

```bash
python3 -m http.server 8171 --bind 127.0.0.1 --directory docs & server=$!
for name in tube square-round three-levels plate; do
  google-chrome --headless --disable-gpu --user-data-dir="$out/chrome" \
    --no-first-run --disable-background-networking --hide-scrollbars \
    --run-all-compositor-stages-before-draw --virtual-time-budget=3000 \
    --window-size=1200,820 --screenshot="$out/$name.png" --dump-dom \
    "http://127.0.0.1:8171/results/general-sweeps/?view=$name&poster" > "$out/$name.html"
  grep -q "data-ready=\"$name\"" "$out/$name.html" || break
done
kill "$server"
```

## Frozen draws and recorded statistics

The generators and independent reference routines were frozen at `0e36b1ad`
before kernel work. The approved integration base became `8f625cad` without
changing the protocol, reference code or cutoffs. The seed is the first 16
hex digits of each revision below, interpreted as an unsigned big-endian
integer. No filtering, retry or replacement. The named examples were already
known (they are controls, not unseen profiles). The other draws need not be
unique up to similarity. The 288 exposed development sections are not the L1
draw. The wide and tight paths use paired cases, not independent samples.

| Raw observations | Revision / seed source | Rust test target |
|---|---|---|
| [L1](L1-0c07184d.tsv) | `0c07184d9e5539b3b0f80e680753b32a4bbe3cf9` | `regular_sections` |
| [L2](L2-c296fc0e.tsv) | `c296fc0ec397c41ff85884b8bfc1b7c66d716a7f` | `station_operator` |
| [L3](L3-113c5872.tsv) | `113c5872a6d04cf391484a1d2608948902c4220c` | `ruled_lofts` |
| [L4](L4-232d271a.tsv) | `232d271a75ce9344fd367038c29ef28620200297` | `path_sweeps` |
| [L5](L5-0d4e3859.tsv) | `0d4e385965234c7019e06d6803abd88e7d190706` | `station_recipes` |

The TSVs preserve the 628 `ROW` lines in completion order. Fields: marker,
zero-based index, generator key, elapsed construction microseconds, result
(`Ok((parents, spans, controls))` or `Err(reason)`). Four workers. `Ok` means
that the implemented checks passed, **not** that a missing control succeeded.
An `Err` does not necessarily mean the builder refused geometry. The test
harness prints errors as rows; process exit alone is not the verdict.

`node docs/results/general-sweeps/summary.mjs` verifies indices, unique
keys and stratum sizes and produces the following table **without building
any geometry**. Each pair is median / maximum. Time includes all rows;
size fields are available only for OK rows. L1 sizes refer to unit prisms,
not to a planar control count. L2 combines both new outputs, including one
section plan. L4 includes section planning. L5 times compilation, not replay,
editing, STEP export or OCCT. Excludes later independent measurements. Jobs
shared the machine; these are not latency guarantees or a speed comparison.

| Draw | Cases | OK | Time (ms) | Parents | Spans | Controls |
|---|---|---:|---:|---:|---:|---:|
| L1 | edge + grid | 167/168 | 72.843 / 3646.087 | 14 / 160 | 20 / 248 | 152 / 1856 |
| L1 | star | 112/120 | 117.9905 / 6191.004 | 7.5 / 20 | 13 / 39 | 84 / 272 |
| L2 | pair | 50/50 | 45.183 / 390.119 | 8 / 16 | 80.5 / 410 | 664 / 3476 |
| L3 | moderate | 50/50 | 85.028 / 298.986 | 16 / 36 | 16 / 36 | 192 / 512 |
| L3 | strong | 45/50 | 108.7535 / 327.427 | 16 / 36 | 16 / 36 | 192 / 512 |
| L3 | named | 10/10 | 34.362 / 46.615 | 4 / 5 | 4 / 5 | 64 / 72 |
| L4 | tight | 50/50 | 114.2285 / 1020.383 | 4 / 8 | 164 / 1180 | 1390 / 10428 |
| L4 | wide | 50/50 | 91.6255 / 1246.801 | 4 / 8 | 184 / 1330 | 1552 / 11748 |
| L5 | extrusion | 20/20 | 11.8715 / 55.605 | 4 / 8 | 8 / 40 | 48 / 220 |
| L5 | revolution | 18/20 | 59.1105 / 489.252 | 4 / 8 | 40 / 180 | 366 / 1628 |
| L5 | loft | 20/20 | 87.6815 / 237.557 | 16 / 36 | 16 / 36 | 192 / 448 |
| L5 | sweep | 20/20 | 168.3935 / 1228.771 | 4 / 8 | 154 / 610 | 1248 / 5412 |

### What was measured

For provenance only, at each clean revision, with `suite` the target above,
`sha` its full hash, `STATION_OCCT` the standalone reader and `STATION_OUT`
a writable artifact directory, the commands were:

```bash
cargo test --locked --offline --release --test "$suite" --test station_reference
# Historical single execution per lot. Do not repeat this measurement.
STATION_RESERVED_SHA=$sha cargo test --release --locked --offline --test "$suite" -- --ignored --exact cohort --nocapture
make check
make check-published-geometry
```

* **L1:** 96 through-only edge cases + 72 grids, then 120 stars. Check
  unit prism area, centre height, oriented structure and planar κ₂. No
  substitution of a 3D condition estimate for the planar one.
* **L2:** compare both bodies to `native_body_rings` and `revolution::revolve`
  by integrated volume and centroid, analytic volume and interior material
  tests. Check one parent per chart. Not an equality of nets or a pointwise
  proof by quadrature. This is not a κ₂ gate.
* **L3:** moderate ±20% and strong ±50% sizes with moving, shape-preserving
  rectangular or round holes, not arbitrary swaps on many holes. Check inverse
  material at physical height and Simpson volume. The 10 fixed cases cover
  scaling, translation, frustum, square–disk and disk–rectangle, with/without
  a hole. Their mixed area uses the boundary integral in `tests/ruled_lofts.rs`
  for the selected rail correspondence, not an inverse classification. This
  named-case adapter is not part of the original frozen reference module.
* **L4:** 25 planar + 25 spatial monotone chains per stratum. Guldin volume
  and inverse transport on the quarter-turn family, parent continuity and
  segment count. Only the wide stratum gates spatial κ₂. Non-quadrant arcs,
  matrix rounding, closed seams and U returns are separate development tests.
* **L5:** 20 each: extrusion, revolution, moderate loft, wide path. Reopen
  exact payload, change length, axis offset, height or first radius, require
  unchanged connectivity on success or unchanged revision on refusal. The rows
  do not count accepted edits separately. Compare analytical and native volume,
  then OCCT validity, shell count and moments on the original output. No
  assertion of interactive edit range.

[Independent routines](../../../tests/references/stations/oracle.rs) use
extracted native Bézier nets, independent basis and derivative evaluation,
12-point Gauss per direction (midpoint in the linear prism direction) and
`2e-7 max(1, |reference|)` numerical QA in mm units. They share extraction
with the kernel. Interior Gauss nodes test material where noted; they do not
supply systematic exterior probes, nor do they replace the certificates.
The named loft control and L5 lack independent inverse tests. The one-shell
reader stops before moments on its two failures. Keep all gaps visible.

### Failures and replay keys

No sampled impossibility was used to reduce a denominator. The nine L1
non-passes had positive maps and passed the independent area check, but no
planar bound at 50. The keys are `edge/1/16` and each of `star/3/12`,
`star/7/7`, `star/9/9`, `star/13/12` with both `/false` and `/true`. The five
strong L3 non-passes `strong/{4,28,29,32,33}` had no spatial bound at 50.
The strict input-box check at both levels found all 50 strong inputs feasible:
ordering on a separating coordinate is preserved under interpolation. None of
these 14 cases establishes that the actual κ₂ exceeds 50. Both L5 failures
are possible designs, not invalid input. In total: 0 identified impossible,
14 condition limitations, 2 topology/gate mismatches. Missing controls are a
separate campaign limitation, not another counted failure category.

Inspect inputs only, not the builder. `L1` takes the raw row index; `L3`
prints the box check and optionally both section definitions for a strong
case. `L5` lists the sealed-void inputs.

```bash
rustc --edition 2021 -L dependency=target/release/deps \
  --extern solidcraft_trivariate="$(ls target/release/deps/libsolidcraft_trivariate-*.rlib | head -1)" \
  "$d/inspect.rs" -o "$out/inspect"
"$out/inspect" L1 0c07184d9e5539b3 40
"$out/inspect" L3 113c5872a6d04cf3 4
"$out/inspect" L5 0d4e385965234c70
```

## Two retained STEP files

After the draw, `cavities.cpp` read the existing L5 exports **without
rebuilding or repairing them**. This supplementary diagnosis does not
supersede the frozen [reader](../../../tests/references/compiled_sweep_step.cpp)
returning 5 before its mass computation. For a centred section with outer
half-widths *a,b*, hole area *A* and axis `x = -R` parallel to Y, the
analytical signed volumes are `2πR(4ab)` and `−2πRA`; both centroids are
`(−R,0,0)`. OCCT values below in mm³, rounded to six decimals.

| Key | a, b, R (mm) | A (mm²) | Outer shell | Inner shell | Solid | Analytic solid | Centroid (mm) |
|---|---|---:|---:|---:|---:|---:|---|
| `revolution/2` | 13, 13, 31 | π | 131670.431297 | −611.915473 | 131058.515824 | 131058.515824 | (−31,0,0) |
| `revolution/16` | 6, 13, 18 | 16 | 35286.368685 | −1809.557368 | 33476.811317 | 33476.811317 | (−18,0,0) |

[Exact files from the draw](cavities.zip) · [SHA-256 manifest](cavities.sha256).
The publication check verifies both archived members against the pinned
manifest, including header timestamps. In table order:

```text
5998e9c774bcba32a6b1e7f5ccc4e4379290fb96ac35667f47581611b33c0b33  check-2139522.step
1ecb08c5cf4f51857358b5fd0d2a0f1ac0d26bc11145d67aad71d92e437093eb  check-2140289.step
```

## Supplementary checks, not new draws

Build OCCT readers as follows. Extract the two archived observations for
read-only inspection. No reserved execution is needed. Each witness on the
four illustrative models checks both sides of a boundary at 0.001 mm in
the original coordinates and
under `(x,y,z) → (2z+13, 2x−23, 2y+41)`. OCCT returned the expected 12, 16,
16 and 16 classifications for the square-to-circle, three-level, plate and
tube cases. Volume scaled by eight and centroids followed the transform.

```bash
libs=(-lTKSTEP -lTKXSBase -lTKTopAlgo -lTKBRep -lTKG3d -lTKMath -lTKernel)
c++ -std=c++17 -isystem /usr/include/opencascade tests/references/compiled_sweep_step.cpp -o "$out/occt" "${libs[@]}"
c++ -std=c++17 -isystem /usr/include/opencascade "$d/probe.cpp" -o "$out/probe" "${libs[@]}"
node "$d/probe.mjs" "$cli" "$out/occt" "$out/probe"
c++ -std=c++17 -isystem /usr/include/opencascade "$d/cavities.cpp" -o "$out/cavities" "${libs[@]}"
unzip -q "$d/cavities.zip" -d "$out/retained"
(cd "$out/retained" && sha256sum -c -) < "$d/cavities.sha256"
"$out/cavities" "$out/retained/check-2139522.step"
"$out/cavities" "$out/retained/check-2140289.step"
```

### Sealed-void probes (post-draw diagnosis)

On the two archived files only, OCCT classified 9/9 points per solid as
expected, independently of the signed integrals. At `y = 0`, choose a
radial direction `(3/5, 0, 4/5)` away from quadrant seams. The offset `t`
from the swept section centre is material exactly when `h < |t| < a`,
where `h` is the hole radius or square half-width. Check the void centre
and both sides of each of the four crossings at 0.001 mm. These 18 checks
are separate from both the 60 illustration checks and the frozen outcomes.

```bash
void_probe() {
  awk -v r="$2" -v a="$3" -v h="$4" '
    function test(t,inside) { printf "%.8f 0 %.8f %d\n", .6*(r+t)-r,.8*(r+t),inside }
    BEGIN {
      test(0,0)
      for (s=-1; s<=1; s+=2) {
        test(s*(h-.001),0); test(s*(h+.001),1)
        test(s*(a-.001),1); test(s*(a+.001),0)
      }
    }' | "$out/probe" "$out/retained/$1"
}
void_probe check-2139522.step 31 13 1
void_probe check-2140289.step 18 6 2
```

## Engineering limits

The section planner examines up to 16 genuine corners **per arrangement
face**. It uses local direct choices or quadrilateral fans and can stop at
the first arrangement meeting the cap. This is not a global optimum. Loft
collars and common affine transport avoid an unverified nearest-corner or
free-form interpolation. Unsupported correspondences refuse. Rational quarter
turns use the half-angle law instead of rounding an irrational central weight.
Only open multi-segment chains that overflow exact control storage can use
bounded common-matrix rounding. A conservative radius support or an unproved
separating plane is not an exact minimum radius or a positive collision
witness. Touching and overlapping U returns are refused as unproved separation.
Structural changes on edit refuse rather than remeshing. No solver, host
adapter, general STEP importer, spline paths, C² lofts or additions qualified.
