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

`oracle.py` currently reads the manifests and checks schemas, source/protocol
revisions, file and mapping hashes, local cell shapes, C0 identifications, and
boundary-set presence. Its assembly and solve entry points deliberately raise
until the frozen pre-run gates are approved and the independent SciPy oracle is
implemented and qualified. This checkpoint includes no stiffness assembly,
solution, energy, or benchmark measurements.

## Pre-run gates still open

- The manifest generator checks the frozen recipe and model hashes, but the
  recipe-to-model rebuild and independent geometry-oracle audit have not been
  rerun in this checkpoint.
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
