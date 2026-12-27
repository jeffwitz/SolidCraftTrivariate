# Claim · conforming finite elements directly from trivariates

The [protocol](protocol.md) was frozen in `6e35635cd` and the generator in
`741a95996` before the reserved replay. This is a feasibility study on
19 public synthetic vertical histories, including repeat shapes, three for
development and 16 reserved. No laboratory or blind population estimate.

## Result at a nominal 6 mm

| Output | Conforming decks | Positive throughout every cell | Invalid cells | Undecided | Cells marked by FieldCraft |
|---|---:|---:|---:|---:|---:|
| Hex20 / Quad8 | 19/19 | 19/19 | 0 | 0 | 352 |
| Hex8 / Quad4 | 19/19 | 17/19 | 40 | 0 | 362 |

Each order has 20,895 elements with 50,250 paired interior faces, including
faces inside a parent. All 16 reserved quadratic meshes passed. Four linear
elements failed in the plate and 36 in the flange. Do not use these two
linear meshes. See [all records](results.csv) and [independent readback](conformity.csv).
The pass column concerns element validity after the topology checks.
A pass does not clear a quality warning.

## Construction and checks

* Read the wide native parent maps, knots, oriented interface windows and
  exterior regions. Propagate breakpoints in both directions by rational
  affine restriction until stable. Budgeted refusal if closure grows too
  large. Only unswapped column charts here. No STEP meshing or CAD change.
* Group corresponding intervals. Use the largest requested subdivision
  count per group. The size estimate uses two chords at transverse sample
  positions, so 6 mm is a target, without a maximum edge guarantee.
* Evaluate each rational map numerically on a doubled grid. Join node
  indices by incidence, never by distance. Use edge parameter midpoints
  for Hex20. The largest relative discrepancy before sharing indices was
  3.09e-16 or less including the 3 mm run. This is a numerical diagnostic.
* Require reversed cycles, one middle node per edge, two owners internally,
  one on the declared skin, closed oriented boundary edges and a connected
  graph. A shared Quad8 gives a single quadratic displacement trace in a
  conforming nodal FE space. Tractions may still jump.
* FieldCraft read each deck and checked the determinant over the full
  polynomial element using Bernstein bounds. A separate reader passed
  serialized connectivity to FieldCraft conformity with a 1e-6 mm
  coincidence check. All 40 decks had the expected free face count, no
  open edges, coincident nodes or mismatched edge nodes. That check also
  passes the two invalid linear meshes, illustrating why both checks matter.

## Cost and remaining risk

Closure before sizing took the total from 691 native spans to 1,681 cells.
The median per-model factor was 1.5 and the maximum 6.375 (16 to 102).
These counts precede the size request. They do not measure overhead at
equal physical resolution.

Only 12 quadratic meshes had zero marks. All 352 warnings concerned scaled
Jacobian below 0.2, including 234 on the flange (minimum 0.052). On the
counterbored plate, 52 of 92 interface records cover only part of at least
one parent face. The 40 parents stay unchanged. Their 64 spans give 204
cells after closure.

| Plate target | Hex20 | Nodes | Interior faces | Marked | Minimum scaled Jacobian |
|---|---:|---:|---:|---:|---:|
| 6 mm | 1,438 | 8,659 | 3,392 | 6 | 0.10454 |
| 3 mm | 8,088 | 40,513 | 21,624 | 20 | 0.09981 |

Refinement alone did not repair the worst corner. Prioritize changing
interior analysis lines under a fixed boundary and a propagation budget.
A polynomial Hex20 approximates a rational boundary. There is no certified
distance bound, global coverage proof, mechanical accuracy result or
qualification for singular fillets here. The skin CSV records a feature
and local side, insufficient on its own for persistent CAD selections.
[H0](../../capabilities/curved-hex-analysis.md) remains open, including
swaps, exact parent restrictions, lineage and quality against the metric.

## Reproduce

From the repository root use a separate FieldCraft checkout at
[370bef3](https://github.com/jeffwitz/fieldcraft/tree/370bef3673d4b42a6502a085a9c0145aed571755)
with its own pinned sibling as required by its build script. Set FC to its
absolute directory. Use Python 3 (NumPy 2.4.4 and SciPy 1.17.1 here).
The STEP written by the native example is never read by this diagnostic.

```sh
set -eu
root=$PWD
work=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1
cargo build --profile iter --example wide_columns
(cd "$FC" && sh scripts/build-iga.sh)
cli=$FC/target/debug/fieldcraft-cli
cd docs/results/native-conforming-hex
study=$PWD
while read -r sha file; do
    stem=${file%.body.json}
    "$root/target/iter/examples/wide_columns" \
      "$root/tests/regressions/closed_arc_columns/cases/$stem.export.json" \
      "$work/$stem" --placed
done < SHA256SUMS
(cd "$work" && sha256sum -c "$study/SHA256SUMS")
python3 -B run.py development "$work" "$work/run" "$cli"
python3 -B run.py reserved "$work" "$work/run" "$cli"
# In a fresh debug build with one matching rlib per crate
deps=$FC/target/debug/deps
rustc --edition 2024 independent.rs -o "$work/check" -L "dependency=$deps" \
  --extern "fieldcraft_mesh=$(echo "$deps"/libfieldcraft_mesh-*.rlib)" \
  --extern "fieldcraft_model=$(echo "$deps"/libfieldcraft_model-*.rlib)"
LC_ALL=C "$work/check" "$work"/run/*.inp > "$work/conformity.csv"
python3 summarize.py "$work/run" "$work/conformity.csv" > "$work/results.csv"
```

Per-deck JSON includes the quality report and marked element IDs.
Review all failures. The summary script stops on missing or inconsistent
readback instead of dropping a row.
