# P2 development diagnostic

[Scope and policy](../../capabilities/section-search.md). Capability, not
qualification. Compare against P1 `9d53c06a` on the same exposed P0 jobs.
Keep both extra witnesses out of the 500. No historical or reserved change.

## Reproduction

Use a private `CARGO_TARGET_DIR`, a new scratch directory `D`, previously
recorded P1 outputs `P1` and the station OCCT reader `STATION_OCCT`.

```sh
export STATION_OUT="$D/readback"
mkdir -p "$STATION_OUT"
cargo test --locked --offline --profile iter --no-fail-fast \
  --test section_search --test section_refinement --test regular_sections
python3 -B -m unittest discover -s tests -p test_section_census.py
cargo build --locked --offline --profile iter --example section_census
P=scripts/experiments/section_census
T="$CARGO_TARGET_DIR/iter"
python3 -B "$P/search.py" "$P1" "$D/outputs" --adapter "$T/examples/section_census"
rustc --edition 2021 "$P/export.rs" --extern solidcraft_trivariate="$(ls -t "$T"/deps/libsolidcraft_trivariate-*.rlib | head -1)" -L dependency="$T/deps" -o "$D/export"
python3 -B "$P/check_step.py" "$D/outputs" "$D/step" --export "$D/export" --reader "$STATION_OCCT"
```

The first mobile pilot still missed 53 inputs. Retain the protected rays,
check the full dyadic support lattice and try displacements of the entire
row as well as neighboring splits. A failed initial assertion on `notch-11`
compared the winning upper bound to that of a more expensive static layout.
Both reach 7, but with 11 versus 12 spans. The regression checks **both**
full best scores: static 11/9/9/6, mobile 11/9/7/7 in span, parent, volume
and angle order. No change to production selection for that assertion.

Do not infer supported edge operations, performance, host replay, solver
admissibility or default eligibility from an offline diagnostic. In particular
report P1 regressions even though P1 did not require a support-capacity check.
