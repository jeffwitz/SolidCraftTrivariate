# Frozen elasticity manifest interface

This directory contains solver-neutral structural inputs for the frozen
[Rust/G+Smo elasticity protocol](../../../docs/results/rust-gismo-fieldcraft-elasticity-protocol.md).
The protocol was frozen at commit
`17cb84e39a15d44f8fa58e248790ad2de18fdeba`, against source revision
`8f9639ebc8ab888918dc3722b052476c25911287`.

`manifests/index.json` indexes one JSON manifest for each of the five frozen
FieldCraft cases at h0, h1, and h2. Its SHA-256 is
`79188b1c7c522b2d8aec5d92399a93868b52087f72db1f866a106421335fcbc7`. Each
entry also contains the manifest file hash and hashes for the Rust canonical
map and G+Smo target map. The generator verifies each recipe and model against
the input hashes frozen in the protocol.

Each manifest stores exact integer homogeneous Q2 controls in
u-major/v-middle/w-fastest local order. The generator degree-elevates each
source block and applies exact dyadic midpoint restrictions to form the
children. It derives interface pairs from the source incidence and orientation
records, verifies projective equality of the rational face traces and a
constant face-weight ratio, then unions the matching scalar control IDs. The
frozen structural expectations are 10, 80, and 640 cells; 171, 975, and 6,399
scalar DOFs; 513, 2,925, and 19,197 vector DOFs; and 11, 164, and 1,616 C0
face pairs at h0, h1, and h2 respectively.

`implementation_maps.rust` is the canonical local-to-global scalar map
reconstructed from the Rust topology and child ordering. The
`implementation_maps.gismo_expected` map uses the same canonical IDs as a
target for the adapter. **It is not a measurement of G+Smo's native DOF
numbering.** Before any solve, the G+Smo adapter must export its actual
`gsDofMapper` mapping, produce the explicit permutation to these canonical IDs,
and show that all cells, interface constraints, vector components, support
faces, and load faces agree. A count match by itself does not pass that gate.

`oracle.py` is the structural front end for the independent SciPy oracle. It
checks the frozen source hashes, independently degree-elevates and subdivides
the source homogeneous controls with exact rational arithmetic, derives child
interfaces from source incidence/orientation, reconstructs the canonical C0
union map, verifies projective interface traces and boundary sets, and checks
manifest/index hashes. Its assembly and solve entry points deliberately raise
until the frozen pre-run gates are approved and the numerical SciPy oracle is
implemented and qualified. This checkpoint includes no stiffness assembly,
solution, energy, or benchmark measurements.

## Completed recipe-to-model gate

The recipe-to-model gate was rerun with the frozen Rust source tree and a
versioned checker. Build the binary with:

```bash
CARGO_TARGET_DIR=/tmp/sct-s51-rust-target rtk cargo build --release --locked --offline --bin solidcraft-trivariate
```

Then run:

```bash
rtk python3 scripts/benchmarking/gismo_fieldcraft/verify_recipe_rebuild.py --binary /tmp/sct-s51-rust-target/release/solidcraft-trivariate --report tests/references/gismo_elasticity/prerun_recipe_rebuild.json
```

The checker pins binary SHA-256
`55c179ac42c3880682c80de843b745b35fda41b4f0aa4138924eba7189238ed8`, verifies
that `src/`, `plugins/`, and `Cargo.lock` match the frozen source revision,
rebuilds each recipe into a temporary directory, and compares the output bytes
and hashes with the tracked model. All five cases passed; per-case hashes and
rebuild durations are in
[`prerun_recipe_rebuild.json`](prerun_recipe_rebuild.json). This verifies
fixture reproducibility only. It is not a mechanical measurement and does not
run `solve-job`.

## Pre-run gates still open

- The separate independent geometry-oracle audit has not yet been rerun.
- The protocol pins G+Smo release `v26.09.0` at
  `0cf223f37f1ccb367dd7253937cee01c22ef881e` and gsElasticity release
  `v26.09.0` at `48967e96d7c38ec84df62f6cedae275c11a75570`. Configure explicit
  checkouts and verify their full SHAs; G+Smo's optional gsElasticity SHA is
  commented out at the pinned revision, so its default fetch must not follow a
  moving branch.
- The G+Smo adapter has not demonstrated that its actual `gsDofMapper`
  reproduces the expected C0 multiplicity and canonical cell map. Export and
  compare that permutation before any solve.
- The existing Rust raw-NURBS test is source evidence only in this checkpoint;
  it has not been run. No Rust solve, G+Smo solve, or benchmark measurement was
  executed here.
- The independent SciPy oracle remains a reader and gate-locked skeleton. Its
  assembly, affine-patch qualification, tiny multipatch check, locked
  environment, and h0 q16 cross-check still need qualification before either
  production solver runs.

Reproduce the neutral files from the repository root with:

```bash
rtk python3 scripts/benchmarking/gismo_fieldcraft/manifest.py
```

Run only the structural pre-run checks with:

```bash
rtk python3 -m unittest discover -s tests/references/gismo_elasticity -p 'test_manifest.py' -v
```
