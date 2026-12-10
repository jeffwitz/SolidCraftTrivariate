# FieldCraft Rust/G+Smo elasticity comparison at h1 and h2

**Kind: Claim.** This report records a fixed-space solver-agreement
comparison. It is not a performance study and does not claim general solver
equivalence or continuum convergence.

## Result

Rust and G+Smo/gsElasticity independently solved the same audited FieldCraft
bracket geometry using rational Q2 analysis spaces with C0 interfaces. The
frozen q16 comparison passed at both refinement levels:

| Level | Analysis patches | C0 interfaces | Scalar / vector DOFs | Result |
| --- | ---: | ---: | ---: | --- |
| h1 | 80 | 164 | 975 / 2,925 | 20/20 gates passed |
| h2 | 640 | 1,616 | 6,399 / 19,197 | 20/20 gates passed |

Both levels use the same persistent ten-parent design geometry. Their
analysis-patch counts differ because the frozen Q2 C0 spaces subdivide the
design parents uniformly. The explicit G+Smo mapper was verified against the
canonical maps, and every oriented trace pair matched for all displacement
components.

| Metric | h1 | h2 | Frozen limit |
| --- | ---: | ---: | ---: |
| Rust strain energy (N·mm) | 149.14118735253948 | 151.5042774965778 | — |
| G+Smo strain energy (N·mm) | 149.14118735259706 | 151.5042774961427 | — |
| Relative energy difference | 3.861e-13 | 2.872e-12 | ≤ 2e-8 |
| Relative L2 difference of canonical displacement coefficients | 8.112e-13 | 3.389e-12 | ≤ 2e-8 |
| Rust reduced residual | 8.484e-11 | 8.854e-11 | ≤ 1e-8 |
| G+Smo reduced residual | 8.894e-11 | 9.713e-11 | ≤ 1e-8 |
| Rust force balance | 3.918e-11 | 2.682e-11 | ≤ 1e-6 |
| G+Smo force balance | 3.857e-11 | 2.786e-11 | ≤ 1e-6 |
| Rust moment balance | 4.486e-12 | 1.478e-11 | ≤ 1e-8 |
| G+Smo moment balance | 7.079e-12 | 1.700e-11 | ≤ 1e-8 |
| Rust work/energy error | 6.232e-14 | 1.386e-13 | ≤ 1e-8 |
| G+Smo work/energy error | 3.716e-14 | 1.848e-13 | ≤ 1e-8 |

At both levels the independent boundary audit gives a loaded area of 320
mm² and a resultant of +2,000 N in x. The Rust and G+Smo integrations match
that audit within the frozen tolerances. The q16 C0 h1/h2 protocol and exact
limits were committed before either level was solved.

## Qualification and interpretation

- h1: 1,476 scalar C0 trace pairs (4,428 component pairs), 20 support sides,
  and four loaded sides.
- h2: 14,544 scalar C0 trace pairs (43,632 component pairs), 80 support
  sides, and 16 loaded sides.
- The G+Smo solver's independently recomputed residuals are below the frozen
  acceptance limit at both levels.
- The Rust energies reproduce the historical h1/h2 PA5 values. Those values
  are regression references only; the acceptance evidence is the cross-engine
  comparison and its independent boundary audit.
- h0 q16/q32 had already passed 104/104 gates with the same geometry. This
  campaign did not rerun or alter h0.

This claim establishes agreement on these fixed h1/h2 spaces at q16. It does
not establish quadrature convergence at h1 or h2, convergence to a continuum
solution, agreement on other geometries, C1/G1 coupling, general partial
interface mechanics, or a performance advantage. Performance measurements
remain a separate future study.

## Reproduction and artifacts

The protocol and pre-run pins are in
[the frozen q16 protocol](../rust-gismo-fieldcraft-h1-h2-protocol.md) and
[run-pins.md](run-pins.md). The run-pin record was pushed before any h1/h2
mechanics run. It identifies the source and executable revisions, every
input hash, the G+Smo validation-only readbacks, commands and output paths.

Per-level details are in [h1-checkpoint.md](h1-checkpoint.md) and
[h2-checkpoint.md](h2-checkpoint.md). The comparison JSON files contain all
gate values:

- [h1 comparison](h1-comparison-q16.json)
- [h2 comparison](h2-comparison-q16.json)

The G+Smo solve outputs contain sparse stiffness matrices and are archived
losslessly to keep the repository artifact sizes practical. Decompress with
`gzip -cd` and verify against the uncompressed SHA-256 in each checkpoint:

- [h1 G+Smo output](h1-gismo-q16.json.gz)
- [h2 G+Smo output](h2-gismo-q16.json.gz)

The Rust solve outputs and short command logs remain as JSON and `.log`
artifacts beside the comparisons. The h1/h2 bundle exporter and comparator
have focused synthetic tests; G+Smo readback verified h0, h1 and h2 before
the mechanical invocations.

## Validation performed

- `PYTHONDONTWRITEBYTECODE=1 rtk python3 -m unittest tests.references.gismo_elasticity.test_hlevel_gismo_bundle tests.references.gismo_elasticity.test_h0_gismo_bundle -v` — 13 tests passed.
- `PYTHONDONTWRITEBYTECODE=1 rtk python3 -m unittest tests.references.gismo_elasticity.test_hlevel_comparison -v` — 4 tests passed.
- CMake Release build of `fieldcraft_elasticity` from the pinned candidate sources — passed.
- G+Smo `--validate-only` readback of h0, h1 and h2 — passed; no mechanics were assembled or solved by those readbacks.
- h1 and h2 post-run comparison — 20/20 gates passed at each level.
- Compressed G+Smo solve artifacts passed `gzip -t`; decompressed SHA-256 values match the original run outputs.
- `rtk git diff --check` — passed.
