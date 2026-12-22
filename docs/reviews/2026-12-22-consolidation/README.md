# Capability: consolidation regression gates

These are engineering regressions, **not** a qualification receipt. The
[interface comparison](../../results/local-interface-cost.md) is a separate
claim on its own two trees. Do not re-draw its held-out cases. No migration,
solver admission, change to D4 or override of the [retirement gates](../../decisions/2026-12-20-single-compiled-volume.md).

## Review order

Use `12040f93` as the strict ancestor for the complete production review.
Each row names the tip containing the tested code; the directed runs used
its source and tests before the accompanying notes were committed. Each
capability can be reviewed as the diff from the preceding row. The timing
branch forks after interface reuse, with only a protocol, report, data and
status. Keep it separate from production changes.

| Tip | Scope | Directed controls |
|---|---|---|
| `1ac06e8c` | [Inventory](../2026-12-22-construction-routes/README.md) | Historical T3 failure `bcfce3e6`; do not overwrite it. |
| `4b5ab790` | [PH collar](../../capabilities/compact-ruled-collars.md) | Original `edge_treatment_curved::noncircular_ph_nurbs_rim_uses_its_true_perimeter_and_curvature`, both treatments; six curved-band tests. A full run on this tip cannot qualify later code. |
| `b0fca154` | [Local extraction](../../capabilities/local-interface-extraction.md) | Native views and parent interfaces; changed controls under identical IDs. |
| `f3b382ab` | [Transport grid](../../capabilities/path-sweeps.md) | `path_sweeps`, `station_operator`, `station_recipes` and both lattice tests. Original short control unchanged; wide bend also checked by native replay and OCCT. |
| `2fb4ab7d` | [STEP affine identity](../../capabilities/native-nurbs-volumes.md) | 11 straight-edge tests, including a true reversal and a cubic gauge; also exercised with the next row. |
| `04877ce5` | [Moving openings](../../capabilities/ruled-lofts.md) | Nine perforated tests including two sets of 50; polygon, polygon-round and ruled regressions also exercised during development. |
| `5684c49a` | [Zero-corner rim](../../capabilities/regular-sections.md) | 16 active regular section and station tests. Check oriented coverage per source span, not the number of derived pieces. |
| `751f10e4` | [Whole-net storage](../../capabilities/whole-net-storage.md) | 39 family integration and 11 targeted library checks, historical model and diagnostic parity. |
| `a4f5dfb7` | [One guarded-sector generator](../../capabilities/guarded-bore-sectors.md) | 39 family integration and 14 targeted library checks including polynomial identities, layer refusals and commutation. |

## Reproduction

Use a private Cargo target for each checkout, `--locked --offline`, and
keep the checkout fixed during each command. T1 now has eight additional
named cases: one true reversal, two moving-opening checks (including an
affine-gauge STEP export), two smooth rims, the radial seam, damaged
shoulder controls and extreme square guards. Large generators, the 12-hole
sweep and PH history remain outside the fast manifest. For an independent
STEP readback also set `STATION_OCCT` and use a private `STATION_OUT`.

```sh
export EDGE_GENERALITY_BASE=$(git rev-parse 12040f93)
make check-edge-generality
make check VALIDATION_NO_CACHE=1
cargo test --profile iter --locked --offline --lib -- curved_band:: path::rounded:: \
  exact::tests triangle_quads:: circular_polygon::sector rational_sector::
cargo test --profile iter --locked --offline --test edge_treatment_curved \
  noncircular_ph_nurbs_rim_uses_its_true_perimeter_and_curvature -- --exact
cargo test --profile iter --locked --offline --test native_nurbs_body_views \
  --test nurbs_parent_interfaces --test step_rational_straight --test regular_sections \
  --test station_operator --test station_recipes --test path_sweeps --test perforated_lofts \
  --test polygon_lofts --test polygon_round_lofts --test ruled_lofts
cargo test --profile iter --locked --offline --test circular_polygon \
  --test circular_polygon_audit --test counterbores --test counterbores_audit \
  --test countersinks --test interval_bores --test interval_bores_session \
  --test rational_sector --test face_profile_extrusion --test sketch_bore_chart \
  --test oblique_pockets
```

Compare two CLIs built by `cargo build --release --locked --offline` from
separate clean worktrees, e.g. `5684c49a` and the candidate. The [helper](bore_parity.py)
uses 26 circular-polygon, 26 counterbore and 30 interval inputs, 26 tapered
counterparts, six angular sectors and the historical oblique example. It
compares the output model, audit, diagnostic streams and exit code and
requires any refusal to preserve a pre-existing output. These 115 historical
and derived inputs are regression cases, not a held-out sample. Pair equality
does not substitute for the independent geometric tests.

```sh
python3 docs/reviews/2026-12-22-consolidation/bore_parity.py "$BEFORE_CLI" "$AFTER_CLI"
make check-published-geometry
make check-full VALIDATION_NO_CACHE=1
```

**Hold integration until a complete T3 succeeds on the actual intended
revision.** A passing T2, publication, partial T3 or a run on an ancestor is
not enough. Review the [oblique decision](../../blockers/2026-12-22-oblique-pocket-admission.md)
before changing the historical admission rule. No historical family has
been removed. Remaining migration work includes host identity and undo,
material and mechanical parity and a prospective resource protocol.
