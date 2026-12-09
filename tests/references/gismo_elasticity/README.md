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

`oracle.py` is the structural front end. It checks the frozen source hashes,
independently degree-elevates and subdivides source homogeneous controls with
exact rational arithmetic, derives child interfaces from source incidence and
orientation, reconstructs the canonical C0 union map, verifies projective
interface traces and boundary sets, and checks manifest/index hashes.

`scipy_oracle.py` implements rational Q2 basis values and derivatives,
geometry Jacobians, isotropic stiffness assembly, surface traction integration,
and support-DOF mapping directly from manifest cells. A generic reduced sparse
solver supports synthetic qualification tests. The FieldCraft reference-solve
entry point fails closed until the listed pre-run gates pass; no FieldCraft
assembly or solve was executed in this checkpoint.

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
  moving branch. The actual configured build from these SHAs is still open.
- The owner reports a passing asymmetric XML wrapper witness: two patches, one
  interface, 396 free DOFs with the interface versus 432 without it, 90 trace
  pairs at identical indices, q16 affine residual `7.73962e-11`, trace error
  `2.22e-16`, position error `2.842e-14`, and derivative error `7.105e-14`.
  This qualifies that two-patch wrapper witness only. The actual `gsDofMapper`
  permutation for the 15 FieldCraft manifests remains unverified.
- The existing Rust raw-NURBS test is source evidence only in this checkpoint;
  it has not been run. The FieldCraft h0 q16 agreement has not been run.
  Neither is inferred from the synthetic SciPy tests or the owner's wrapper
  witness.
- SciPy is frozen at CPython 3.12.3, NumPy 2.4.4 and SciPy 1.17.1 in
  [`python-version.txt`](python-version.txt),
  [`requirements-oracle.lock`](requirements-oracle.lock), and
  [`oracle_environment.json`](oracle_environment.json). Runtime code rejects
  a different environment. The analytic single-patch, two-patch C0, and
  constant-traction tests run only on synthetic geometry:

  ```bash
  PYTHONDONTWRITEBYTECODE=1 rtk python3 -m unittest discover -s tests/references/gismo_elasticity -p 'test_scipy_oracle.py' -v
  ```

  These tests verify energy, free residual, force/moment balance, matching
  interface IDs and traces, and traction area/resultant/moment. They do not
  qualify the FieldCraft reference solve.

The structural and SciPy-only suites can be run together with:

```bash
PYTHONDONTWRITEBYTECODE=1 rtk python3 -m unittest discover -s tests/references/gismo_elasticity -p 'test_*.py' -v
```

At this checkpoint that command passed 10 tests in 17.920 s. It includes a
single rational affine patch, two adjacent rational patches sharing nine C0
trace IDs with a non-unit constant face-weight ratio, and a unit-area constant
traction face. The affine tests check coefficient recovery, strain energy,
free residual, and force/moment equilibrium. The total is a test duration, not
a FieldCraft performance observation. The recorded Python/NumPy/SciPy versions
match the protocol; the campaign machine and full runtime manifest remain a
pre-run gate.

Reproduce the neutral files from the repository root with:

```bash
rtk python3 scripts/benchmarking/gismo_fieldcraft/manifest.py
```

Run only the structural pre-run checks with:

```bash
rtk python3 -m unittest discover -s tests/references/gismo_elasticity -p 'test_manifest.py' -v
```
