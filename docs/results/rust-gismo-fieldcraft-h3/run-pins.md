# FieldCraft h3 q16 pre-run pins

**Kind: Claim. Pins committed before either h3 mechanics invocation.**

This record authorizes exactly one sequential Rust q16 solve followed by one
G+Smo/gsElasticity q16 solve under the separate frozen scope in
[`rust-gismo-fieldcraft-h3-protocol.md`](../rust-gismo-fieldcraft-h3-protocol.md).
The protocol SHA-256 is
`c439717f25068455f75fc199379afc28b2a55f2c1c618c0ca55762d2d6749c25`.
The source tree immediately before this pin commit is
`677edf60a52ca2f591f5a3e2d21e9e22112391df`; after this commit, only the
outputs and result report may be added before comparison. No h3 mechanics had
run when these pins were prepared.

The pre-existing modified
`tests/references/gismo_elasticity/campaign_environment.json` is excluded: it
is not read by the preparation, export, validation, solver or comparison
commands below. No source under `src/`, `tools/gismo/` or `Cargo.lock` changed
after the pinned executables were built.

## Frozen h3 inputs

| Input | SHA-256 |
| --- | --- |
| FieldCraft x64_y64 native model | `82fb0d3f7a0977a47c705886d13632900dc62429be572231fc4f152a38688e09` |
| h3 protocol | `c439717f25068455f75fc199379afc28b2a55f2c1c618c0ca55762d2d6749c25` |
| h2 source job | `8e9bed4d60b71c51ea3de1170f5f85b0655798953e0beec53d9187f2d5de6372` |
| h3 q16 job | `fc4ddcd2615028616caa73494fca547f509d96d2845047d644071e6aa62bdf0e` |
| h3 index | `9b5f24346a00704a9c75d952fbb569ab103c7862bbd645e8958818adfbd4e816` |
| h3 manifest | `c818eaf0824926afac1ed2f474e976ef8c92755e866c84f927fb875d4b81b0b2` |
| h3 export pins | `a116c223733ed6234948205c0f0cc023090486bcc915a8ba49885c40aa15c14c` |
| h3 G+Smo mapper audit | `038ea3274d64a64b88848c5f15847ce7ab02a58e66a2f4f5a0b94829c846de8e` |
| h3 boundary/load audit | `be5bfdedf356dd6ee056667e2386a4d1a30901eb76ee8610050b7d2fa236675c` |

Preparation scripts are separately pinned:

| Script | SHA-256 |
| --- | --- |
| `manifest_h3.py` | `ae7d877c62fe987a46a4b3b3231d079673ce61a0690a68cd284e18130c6245a6` |
| `audit_h3_inputs.py` | `a0094722c4f25a0b88bd8c804547fb0ecfdb2b1d7bff1900bf43adb8965be996` |
| `prepare_h3_job.py` | `c7acfe393bdb161c3ed6a54deb489a41f564740298078af678eb29979713d271` |
| `export_hlevel_bundle.py` | `05f983a0e57959cc1baaaf477e6af9e8d2353e571f6460d1ea291f9a11499764` |
| `compare_hlevel_results.py` | `fc52b257e2ecbe1d8e6241f71f0795ccf5ddb907cfcbc194efc9bcedfcf723b8` |

The integrated pre-measurement input suite passed on candidate commit
`677edf60a52ca2f591f5a3e2d21e9e22112391df`:

```text
PYTHONDONTWRITEBYTECODE=1 rtk python3 -m unittest \
  tests.references.gismo_elasticity.test_h3_inputs \
  tests.references.gismo_elasticity.test_h3_job_preparation \
  tests.references.gismo_elasticity.test_hlevel_gismo_bundle \
  tests.references.gismo_elasticity.test_hlevel_comparison \
  tests.references.gismo_elasticity.test_h0_gismo_bundle -v
Ran 32 tests in 104.587s — OK
```

The h1 and h2 result records were also rechecked with the new streaming
comparator; each retained all 20/20 frozen gates. The synthetic h3 comparison,
frozen-job/mapper/boundary tamper refusals, malformed matrix nesting refusal,
and large ignored-matrix memory test are included in the 32-test run.

## G+Smo bundle and readback

The h3 bundle was exported to
`/tmp/sct-gismo-h3-bundle-integrated-20261210`. Its complete input files are:

| File | SHA-256 |
| --- | --- |
| `geometry.xml` | `89250c21072eedfcccff158710f59967216bfe870af286427d175c238e433d67` |
| `geometry-map.json` | `14c4d385f257d29ec61b5be775afd92814d3cbab2d9b067a757d14ea25ff973d` |
| `boundary-map.json` | `22ce8d90b1aa9da44ae697932f1ddf543c0b1f17745dc7f81754ffa05a05b8f3` |
| `analysis-map.json` | `1f723487951dd412d9a417383e44b046ad54a5ae56280c94ed9ce2742df54801` |
| `source-manifest.json` | `c818eaf0824926afac1ed2f474e976ef8c92755e866c84f927fb875d4b81b0b2` |

Both the no-solve job preparation and bundle exporter were replayed before
this pin. The regenerated job was byte-identical to the committed q16 job;
the regenerated bundle's five file hashes above were byte-identical to the
pinned bundle. Reproduction commands:

```sh
PYTHONDONTWRITEBYTECODE=1 rtk python3 \
  scripts/benchmarking/gismo_fieldcraft/prepare_h3_job.py \
  --output /tmp/sct-gismo-h3-job-repro-20261210.json
PYTHONDONTWRITEBYTECODE=1 rtk python3 \
  scripts/benchmarking/gismo_fieldcraft/export_hlevel_bundle.py \
  --level 3 \
  --output /tmp/sct-gismo-h3-bundle-repro-20261210 \
  --quadrature-order 16
```

The regenerated job SHA-256 was
`fc4ddcd2615028616caa73494fca547f509d96d2845047d644071e6aa62bdf0e`.

The C++ reader `--validate-only` output is
`/tmp/sct-gismo-h3-validation-integrated-20261210.json`, SHA-256
`f7299cae9f12bba1d7a25e3235c68196e7b611d31a6aab50ea315946f6448b48`.
It confirmed 5,120 patches, 14,144 interfaces, 2,432 exterior sides, 45,951
scalar / 137,853 vector DOFs, 127,296 scalar / 381,888 XYZ trace pairs and
the 64 loaded sides. It reports `solver_invoked=false` and
`mechanics_assembled_or_solved=false`. The exact command was:

```sh
rtk env LD_LIBRARY_PATH=/tmp/gismo-s51-pinned/install/lib /usr/bin/time -v \
  /tmp/sct-gismo-h3-integrated-build/fieldcraft_elasticity \
  --bundle /tmp/sct-gismo-h3-bundle-integrated-20261210 \
  --quadrature-order 16 \
  --output /tmp/sct-gismo-h3-validation-integrated-20261210.json \
  --validate-only
```

Observed readback: 10.04 s elapsed; maximum RSS 2,096,492 KB; exit code 0.

## Executables and toolchain

| Component | Source/build pin | SHA-256 or revision |
| --- | --- | --- |
| Rust CLI | Source commit `23428ea6643b97ae2066446927c3e967866326ac`; `Cargo.lock` `a469156f197f1649e6d5594185ef4e6d8f37ac380c30b908b863fc7e0f320d81`; `rustc 1.99.1 (58cf8f9c3 2026-10-13)`, Cargo `1.99.1 (5f94df478 2026-08-27)`; release/offline build | `2a5f1f6c9dbf51699fd2cdcc8c958e133a930de29d7db6223d74baf2181ef2d2` |
| G+Smo driver | Candidate C++ source revision `d802e5fa8d50cee0e034c4e28929696c2481e4e5`; Release, GNU C++ 13.3.0, CMake 3.28.3 | `cd59f228aa6c0fa5a517f8c4950cac75387ce0d3492ff68ffd7e46685704b760` |
| G+Smo | Source commit `0cf223f37f1ccb367dd7253937cee01c22ef881e`, version 26.9.0; runtime library `libgismo.so.26.9.0` | source revision above; library SHA-256 `99cd2e2281565e76657b5fa5a427b3f1495462eef349379b401877146487f110` |
| gsElasticity | Optional source commit `48967e96d7c38ec84df62f6cedae275c11a75570` | external source; no redistribution |

Rust build command:

```sh
rtk cargo build --release --locked --offline --bin solidcraft-trivariate
```

G+Smo driver build commands (using the pinned external installation):

```sh
rtk env PKG_CONFIG_PATH=/tmp/gismo-s51-pinned/install/lib/pkgconfig \
  LD_LIBRARY_PATH=/tmp/gismo-s51-pinned/install/lib \
  cmake -S tools/gismo -B /tmp/sct-gismo-h3-integrated-build \
  -DCMAKE_BUILD_TYPE=Release \
  -DGISMO_SOURCE_DIR=/tmp/gismo-s51-pinned \
  -DGS_ELASTICITY_SOURCE_DIR=/tmp/gismo-s51-pinned/optional/gsElasticity
rtk cmake --build /tmp/sct-gismo-h3-integrated-build --parallel 4 \
  --target fieldcraft_elasticity
```

The driver source hashes are: `fieldcraft_elasticity.cpp`
`ea90bcd920f685995126dd10cf47e551357afab4b7aac34ad018cbff1c85e868`,
`fieldcraft_elasticity_solver.cpp`
`6a26decff70c5db4a2ef02452196129db68aa571362b8beb5dde2ee1ec06d827`,
and `fieldcraft_elasticity_internal.hpp`
`018674d2c231eda9fd0f3e3dbbdb89cb419febabbcf3ec579b0945c94ca368c2`.
G+Smo and gsElasticity remain external and are not redistributed.

## Resources and output handling

Snapshot taken at `2026-12-10 13:11:19 +0100`, immediately before the pin
commit: 33,099,907,072 bytes total RAM; 14,341,017,600 bytes available;
5,351,579,648 of 8,589,930,496 bytes of swap used; 375,834,005,504 bytes
available on the filesystem containing `/tmp`.
The h3 G+Smo readback already
used 2.10 GiB maximum RSS. The h3 solve/serialization peak is not measured;
inspection estimates 8–12+ GiB because the driver retains full and reduced
sparse systems, symmetry-check temporaries and a JSON DOM/string. This is a
material risk, but not a demonstrated blocker at the captured available
memory. Run the engines sequentially and do not start other large jobs. If the
G+Smo process is refused, killed or fails, preserve that result and do not
change the frozen thresholds or omit matrix data.

The 1.58 GB raw G+Smo result / 0.49 GB gzip estimates are extrapolations from
h2 (`198,930,824` raw bytes, `61,966,220` gzip bytes), not h3 observations.
Write the complete result outside the repository, compare it directly with
the complete Rust result, then compress losslessly and record both hashes and
sizes. Do not truncate or filter sparse matrix entries. Planned output paths:

- Rust JSON: `docs/results/rust-gismo-fieldcraft-h3/h3-rust-q16.json`
- Rust log: `docs/results/rust-gismo-fieldcraft-h3/h3-rust-q16.stdout.log`
- G+Smo raw JSON: `/tmp/sct-gismo-h3-results-q16-20261210/h3-gismo-q16.json`
- G+Smo log: `/tmp/sct-gismo-h3-results-q16-20261210/h3-gismo-q16.stdout.log`
- G+Smo gzip after comparison: `/tmp/sct-gismo-h3-results-q16-20261210/h3-gismo-q16.json.gz`
- Comparison: `docs/results/rust-gismo-fieldcraft-h3/comparison-q16.json`

No output path above existed at pin time. Never overwrite an existing result.
The full compressed G+Smo record is not committed to Git; the checkpoint must
include its exact SHA-256, byte size and downloadable artifact path. The
comparison JSON is a gate summary and does not replace the full output.

## Sequential run commands

Run only after this file and the comparator are committed and pushed, and
after rechecking that the pinned input hashes and output paths are unchanged.
Do not run the engines concurrently.

1. Rust q16 (the first actual Rust `solve-job` invocation for this claim):

   ```sh
   rtk /usr/bin/time -v \
     /tmp/sct-gismo-integration-20261209/target/release/solidcraft-trivariate \
     solve-job \
     docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.model.json \
     tests/references/gismo_elasticity/mechanical_jobs/fieldcraft_x64_y64_h3_q16.json \
     docs/results/rust-gismo-fieldcraft-h3/h3-rust-q16.json \
     > docs/results/rust-gismo-fieldcraft-h3/h3-rust-q16.stdout.log 2>&1
   ```

2. G+Smo/gsElasticity q16:

   ```sh
   rtk env LD_LIBRARY_PATH=/tmp/gismo-s51-pinned/install/lib /usr/bin/time -v \
     /tmp/sct-gismo-h3-integrated-build/fieldcraft_elasticity \
     --bundle /tmp/sct-gismo-h3-bundle-integrated-20261210 \
     --quadrature-order 16 \
     --output /tmp/sct-gismo-h3-results-q16-20261210/h3-gismo-q16.json \
     --run-r2 \
     > /tmp/sct-gismo-h3-results-q16-20261210/h3-gismo-q16.stdout.log 2>&1
   ```

3. Compare the complete files, before compression:

   ```sh
   PYTHONDONTWRITEBYTECODE=1 rtk python3 \
     scripts/benchmarking/gismo_fieldcraft/compare_hlevel_results.py \
     --level 3 \
     --rust-result docs/results/rust-gismo-fieldcraft-h3/h3-rust-q16.json \
     --gismo-result /tmp/sct-gismo-h3-results-q16-20261210/h3-gismo-q16.json \
     --output docs/results/rust-gismo-fieldcraft-h3/comparison-q16.json
   ```

The h3 claim compares solved observables and mapped displacement coefficients;
it does not claim h3 K/F matrix equality. h0 remains the direct cross-engine
K/F comparison. The first h3 refusal or numerical failure remains part of the
record and must not be replaced silently.
