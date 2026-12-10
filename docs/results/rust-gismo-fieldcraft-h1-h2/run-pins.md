# FieldCraft h1/h2 q16 run pins

**Kind: Claim. Pre-run pins for the frozen h1/h2 comparison protocol.**

This record is committed before the h1/h2 mechanical solver invocations. It
pins the implementations, inputs, validation readbacks, commands and output
paths for the comparison in
[`rust-gismo-fieldcraft-h1-h2-protocol.md`](../rust-gismo-fieldcraft-h1-h2-protocol.md).
The protocol SHA-256 is
`52a536b1a14353499591977d10685d6b760e11d3a9835be2d871be6761bd914d`.

The candidate source tree immediately before this pin commit was
`f93d478d9e68fa3906eec223870a5f8e396d7d50`. The only pre-existing modified
file in that worktree is `tests/references/gismo_elasticity/campaign_environment.json`;
it is not read by these commands and is not included in this commit. No
solver had run when this record was prepared.

## Executables and source revisions

| Component | Source revision and build | Executable SHA-256 |
| --- | --- | --- |
| Rust CLI | Source commit `23428ea6643b97ae2066446927c3e967866326ac`; no changes to `src/` or `Cargo.lock` through the candidate tree. `rustc 1.99.1 (58cf8f9c3 2026-10-13)`, Cargo `1.99.1 (5f94df478 2026-08-27)`. | `2a5f1f6c9dbf51699fd2cdcc8c958e133a930de29d7db6223d74baf2181ef2d2` |
| G+Smo driver | Adapter commit `b61bbf310fdbc883af33073d69a3e4c4674e0a81`, integrated into the candidate tree before this pin. Release build with GNU C++ 13.3.0 and CMake 3.28.3, using pinned G+Smo and gsElasticity below. | `667bf2e8f03fc0d3b30600b0d38e5926836bfa3b969e108c582fd4574b557cd1` |
| G+Smo | Source commit `0cf223f37f1ccb367dd7253937cee01c22ef881e`, version 26.9.0; runtime library directory `/tmp/gismo-s51-pinned/install/lib`. | External dependency; no source or binary is redistributed. |
| gsElasticity | Source commit `48967e96d7c38ec84df62f6cedae275c11a75570`; optional external build input. | External dependency; no source or binary is redistributed. |

Rust executable path:
`/tmp/sct-gismo-integration-20261209/target/release/solidcraft-trivariate`.

G+Smo executable path:
`/tmp/sct-gismo-hlevels-candidate-build/fieldcraft_elasticity`.

The Rust binary hash is the one recorded by the completed h0 comparison.
The Rust production source and `Cargo.lock` are unchanged from its source
revision. The G+Smo executable was freshly built from the integrated candidate
source using:

```sh
PKG_CONFIG_PATH=/tmp/gismo-s51-pinned/install/lib/pkgconfig rtk cmake -S tools/gismo -B /tmp/sct-gismo-hlevels-candidate-build -DCMAKE_BUILD_TYPE=Release -DGISMO_SOURCE_DIR=/tmp/gismo-s51-pinned -DGS_ELASTICITY_SOURCE_DIR=/tmp/gismo-s51-pinned/optional/gsElasticity
PKG_CONFIG_PATH=/tmp/gismo-s51-pinned/install/lib/pkgconfig rtk cmake --build /tmp/sct-gismo-hlevels-candidate-build --target fieldcraft_elasticity -j2
```

The three C++ source files used by that build have these SHA-256 values:

| File | SHA-256 |
| --- | --- |
| `tools/gismo/fieldcraft_elasticity.cpp` | `6292bce759014810c160695453d9f8c1ebdc55ae63d09c0eb0b2ffd709e1bf13` |
| `tools/gismo/fieldcraft_elasticity_internal.hpp` | `018674d2c231eda9fd0f3e3dbbdb89cb419febabbcf3ec579b0945c94ca368c2` |
| `tools/gismo/fieldcraft_elasticity_solver.cpp` | `6a26decff70c5db4a2ef02452196129db68aa571362b8beb5dde2ee1ec06d827` |

The bundle exporter SHA-256 is
`959d9fe2c8e1e4468583f6c97026548a180718b6cc16b70d94681f18a2df220f`;
the post-run comparator SHA-256 is
`c39d6a9ac1d49dd561ae463f970ac012455e471b43a1de54375a907045946b47`.

## Frozen bundle files and readback

Both bundles were produced by the candidate exporter from the committed
indexed manifests and q16 analysis maps. They contain exactly five files:
`geometry.xml`, `geometry-map.json`, `boundary-map.json`, `analysis-map.json`,
and `source-manifest.json`. They intentionally do not contain the h0-only
`export-audit.json`.

| Level | Bundle path | `geometry.xml` | Geometry map | Boundary map | Analysis map | Source manifest |
| --- | --- | --- | --- | --- | --- | --- |
| h1 | `/tmp/sct-gismo-hlevels-h1-20261210` | `ad90c1589eee354070e0bea9452e2ef64a1b550bb81ba95aff4f3661ef6d9dab` | `95f355949bf88f6dc285eac5e68130a24babc0640b899d09c7ffa2b3a53400f5` | `a980d236ad4c31c3a3da3fd6c4d8da98b4a317d8f07d691b2f9bef8f48064271` | `e41eb0ca67ae7f3c5b4f4117c8d7e6cd3e371776b86b511c75a40ef551557761` | `da50b25fd366a2b008b69250a2ea985e95cfc7cfd934dff325b6005d8adbea00` |
| h2 | `/tmp/sct-gismo-hlevels-h2-20261210` | `f43b5a8fcc51eda611794b07612afd2e996feed82307de9c6302d93d35c07589` | `28bed6723212a537a68603e537644a4c750748a911f9a3c7b22e0c5c266b0274` | `c8ef8285955f78e6965fed4e9939781fe06038d230a83d07a08ef5b047a88cdb` | `40ec43d86ca318a94a6a55ccc6b053285711287f25dcccf79292ba23cc796580` | `45b4c801dff61b989699ba33c9dd7b00ae9441189e1f16bb69fe2eda5f625d34` |

The candidate G+Smo driver was run in `--validate-only` mode against h0, h1
and h2. Every readback reported `solver_invoked=false` and
`mechanics_assembled_or_solved=false`. The h0 semantic payload matched the
previous h0 validation after excluding only invocation path, output path and
binary hash.

| Level | Topology (patches / interfaces / exterior sides) | Scalar / vector DOFs | Checked C0 trace pairs (scalar / XYZ) | Validation JSON SHA-256 |
| --- | --- | --- | --- | --- |
| h0 | 10 / 11 / 38 | 171 / 513 | 99 / 297 | `4f18a9acc46b59ae0359755b0f617f5c4967b1f9642771e159a787fe0a34be94` |
| h1 | 80 / 164 / 152 | 975 / 2,925 | 1,476 / 4,428 | `4037bc6a4447d74dc34a4ca45e86645b6c89a304ce07907989da47a2d29b595a` |
| h2 | 640 / 1,616 / 608 | 6,399 / 19,197 | 14,544 / 43,632 | `b432442df6dd2ff6507dae45200e784c763c353c54f2968a2e6052bf4f1e229f` |

The h1 and h2 G+Smo mapper permutations were verified against the frozen
canonical maps, and every explicit C0 trace pair matched for all displacement
components. The loaded and supported semantic faces match the frozen
boundary selections.

## Mechanical invocations pinned for this claim

Working directory for these commands is the repository root. Runs are
sequential, q16 only, and use the exact committed `outer/profile` jobs. The
G+Smo `--run-r2` mode is the direct mechanics execution mode; unlike
`--run-frozen-pilot`, it does not invoke the h0 authorization gate. This
h1/h2 campaign uses the committed h1/h2 protocol and this run-pin record; it
does not use a cross-language authorization handshake. No timing claim is
made. Each output path must be new.

1. Rust h1:

   ```sh
   rtk /tmp/sct-gismo-integration-20261209/target/release/solidcraft-trivariate solve-job docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.model.json tests/references/gismo_elasticity/mechanical_jobs/fieldcraft_x64_y64_h1_q16.json docs/results/rust-gismo-fieldcraft-h1-h2/h1-rust-q16.json
   ```

2. G+Smo h1:

   ```sh
   LD_LIBRARY_PATH=/tmp/gismo-s51-pinned/install/lib rtk /tmp/sct-gismo-hlevels-candidate-build/fieldcraft_elasticity --bundle /tmp/sct-gismo-hlevels-h1-20261210 --quadrature-order 16 --output docs/results/rust-gismo-fieldcraft-h1-h2/h1-gismo-q16.json --run-r2
   ```

3. Rust h2:

   ```sh
   rtk /tmp/sct-gismo-integration-20261209/target/release/solidcraft-trivariate solve-job docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.model.json tests/references/gismo_elasticity/mechanical_jobs/fieldcraft_x64_y64_h2_q16.json docs/results/rust-gismo-fieldcraft-h1-h2/h2-rust-q16.json
   ```

4. G+Smo h2:

   ```sh
   LD_LIBRARY_PATH=/tmp/gismo-s51-pinned/install/lib rtk /tmp/sct-gismo-hlevels-candidate-build/fieldcraft_elasticity --bundle /tmp/sct-gismo-hlevels-h2-20261210 --quadrature-order 16 --output docs/results/rust-gismo-fieldcraft-h1-h2/h2-gismo-q16.json --run-r2
   ```

5. Compare h1 and h2 independently:

   ```sh
   rtk python3 scripts/benchmarking/gismo_fieldcraft/compare_hlevel_results.py --level 1 --rust-result docs/results/rust-gismo-fieldcraft-h1-h2/h1-rust-q16.json --gismo-result docs/results/rust-gismo-fieldcraft-h1-h2/h1-gismo-q16.json --output docs/results/rust-gismo-fieldcraft-h1-h2/h1-comparison-q16.json
   rtk python3 scripts/benchmarking/gismo_fieldcraft/compare_hlevel_results.py --level 2 --rust-result docs/results/rust-gismo-fieldcraft-h1-h2/h2-rust-q16.json --gismo-result docs/results/rust-gismo-fieldcraft-h1-h2/h2-gismo-q16.json --output docs/results/rust-gismo-fieldcraft-h1-h2/h2-comparison-q16.json
   ```

The acceptance limits are unchanged from the frozen protocol. A failed or
refused result remains a failed result; it is not repaired by changing the
thresholds or replacing the inputs. h0 q16/q32 artifacts are not modified.
