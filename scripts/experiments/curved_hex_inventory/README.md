# Replaying the curved hex inventory

[Freeze](../../../docs/results/curved-hex-inventory-protocol.md) · [report](../../../docs/results/curved-hex-inventory.md).
From the repository root, use a fresh target and output directory, Rust and
Cargo with the locked offline dependencies, Python 3.12 with NumPy 2.5.5,
SciPy 1.18.1, SymPy 1.12 (including mpmath) and Matplotlib 3.11.2. No FEM, STEP reader or solve
needed. The exported STEP is an audit byproduct, not an input to the bounds.

```bash
set -eu
R=$PWD
D=$R/scripts/experiments/curved_hex_inventory
C=$R/docs/results/opening-bevel-fit
A=$(mktemp -d)
export PYTHONPATH=$R/scripts${PYTHONPATH:+:$PYTHONPATH} OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
export CARGO_TARGET_DIR=$A/target
cargo build --release --locked --offline --bin solidcraft-trivariate
lib=$CARGO_TARGET_DIR/release/deps
rustc --edition 2021 -L dependency=$lib --extern solidcraft_trivariate=$(ls "$lib"/libsolidcraft_trivariate-*.rlib) "$D/dump.rs" -o "$A/dump"
(cd "$D" && python3 -m unittest -v test_inventory)
cd "$A"
unzip -q "$C/inputs.zip"
head -4 "$C/inputs.sha256" | sha256sum -c -
for model in feature before; do
  ./dump "$model.json" > "$model.tsv"
  "$CARGO_TARGET_DIR/release/solidcraft-trivariate" audit-native-feature "$model.json" "$model.step" > "$model.audit.json"
  python3 "$D/inventory.py" "$model"
done
python3 "$D/plot.py" feature centres.png
```

The TSV is private scratch data; always regenerate from the checked input in
the same run. Each results directory uses zero-based line offsets in JSONL:
`cells` is keyed by native parent plus exact domain; `proofs` carries cap,
ordered (u,v,w) counts and rational upper bound or **squared** lower bound.
`diagnostic` is sampled only (null for nonfinite condition). `links` has
`[first,second,swap]` with `[cell,axis,side]` on each side. `status` has
one state per link at 50; `one` and `neither` refer to available proposals.
Flips are immaterial to uniform counts; read oriented native interfaces again
for actual gluing. `boundary` has `[side,region_index,feature]` indexing the
unchanged body's `boundary_regions`. `groups` lists unresolved components at
50, not element IDs for a scaled or edited body. Never drive construction by
archived line numbers. Example: `sed -n '680p' feature/cells.jsonl` displays
span 679. Counts and rational decisions should replay exactly; numerical
checks may differ in the last digits.
