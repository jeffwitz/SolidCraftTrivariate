# Planar O-grid replay

[Report](../../../docs/results/section-ogrid.md) · [freeze](../../../docs/results/section-ogrid-protocol.md).
Run the [native inventory setup](../curved_hex_inventory/README.md) through
`./dump feature.json > feature.tsv` first. Use the same Python environment.
With `R` the repository root and `A` the extracted input directory:

```bash
D=$R/scripts/experiments/section_ogrid
export PYTHONPATH=$R/scripts:$R/tests/references:$R/scripts/experiments/curved_hex_inventory:$R/scripts/experiments/boundary_morph${PYTHONPATH:+:$PYTHONPATH}
export MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1
(cd "$D" && python3 -m unittest -v test_section)
cd "$A"
python3 "$D/compare.py" bottom top
python3 "$D/compare.py" front
python3 "$D/draw.py"
```

The companion hash is checked. Generate the TSV afresh from that companion,
never reuse a dump across geometries. `records` follow the filtered ledger
order, `ring_records` alternate inner and outer quads starting with the
lexicographically first arc endpoint. No stable IDs across edited bodies.
