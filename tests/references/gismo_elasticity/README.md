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
target for the adapter. It is not a measurement of G+Smo's native DOF numbering.
The pinned native mapper audit below now exports the actual `gsDofMapper`
permutation for every manifest and checks every C0 trace pair and component.
The support/load mapping and independent q16 surface integral gate is
reported separately in `boundary_load_audit.json`; a mapper count match alone
does not close it.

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

## Pinned native G+Smo mapper audit

`gsdof_mapper_audit.cpp` imports the exact rational Q2 cell controls as
single-span `TensorNurbs3` patches, installs the manifest's explicit whole-side
C0 topology, builds a `gsMultiBasis`, and calls the pinned G+Smo
`createMapper`/`gsDofMapper` once for each displacement component. It does not
include the elasticity assembler and never assembles or solves a mechanical
system. The C++ audit checks the 3×3×3 positive-weight Q2 bases and frozen knot
vectors, and reads actual G+Smo local-to-global indices using its tensor basis
index function. The Python checker compares every local occurrence with the
Rust canonical IDs, verifies bijections for all three component maps, checks
each oriented C0 face pair, and emits both scalar and vector permutations.

The configured build is pinned to G+Smo `0cf223f37f1ccb367dd7253937cee01c22ef881e`
and gsElasticity `48967e96d7c38ec84df62f6cedae275c11a75570`, with
`GISMO_OPTIONAL=gsElasticity`, `GISMO_OPTIONAL_HEAD=OFF`, OpenMP off, and
Pardiso off. The checker verifies source SHAs, CMake cache settings, installed
26.9.0 package/library hashes, and the executable's dynamic G+Smo link before
running.

Configure and build the read-only mapper executable:

```bash
PKG_CONFIG_PATH=/tmp/gismo-s51-pinned/install/lib/pkgconfig rtk cmake \
  -S tests/references/gismo_elasticity \
  -B /tmp/gismo-s51-pinned/mapper-build -DCMAKE_BUILD_TYPE=Release
rtk cmake --build /tmp/gismo-s51-pinned/mapper-build --parallel 2
```

Run the all-manifest audit and write the full permutation artifact:

```bash
rtk python3 scripts/benchmarking/gismo_fieldcraft/audit_gismo_mapper.py \
  --binary /tmp/gismo-s51-pinned/mapper-build/gsdof_mapper_audit \
  --gismo-source /tmp/gismo-s51-pinned \
  --gselasticity-source /tmp/gismo-s51-pinned/optional/gsElasticity \
  --gismo-build /tmp/gismo-s51-pinned/build \
  --gismo-install /tmp/gismo-s51-pinned/install \
  --output tests/references/gismo_elasticity/gismo_mapper_audit.json
```

All 15 maps passed: h0/h1/h2 report 10/80/640 patches, 171/975/6,399
scalar DOFs, and 11/164/1,616 interfaces. Every oriented C0 control pair is
equal in all three actual component maps. Componentwise G+Smo global IDs map
bijectively to the canonical Rust IDs; the vector map is explicitly recorded
as `3*canonical_scalar_id+component`. The report SHA-256 is
`df3476d40cd831c0c5cce032db14d4cfeb20eeb966900e5f3e9b3118d890e59a`.
Revalidate the committed artifact with:

```bash
PYTHONDONTWRITEBYTECODE=1 rtk python3 -m unittest \
  discover -s tests/references/gismo_elasticity -p 'test_gismo_mapper.py' -v
```

This verifies native numbering and C0 glue only. Support and load face
selection and geometric load integration are checked by the separate audit
below; this mapper artifact does not qualify FieldCraft mechanics or the q16
h0 comparison.

## Support/load and q16 geometric audit

`gsdof_surface_integral_audit.cpp` imports the frozen Q2 geometry into the
pinned G+Smo build and integrates only the selected boundary geometry using
its q16 Gauss rule. It has no elasticity assembler and emits area, resultant,
and moment for a constant traction. `audit_boundary_loads.py` reproduces the
Rust feature-plus-exact-homogeneous-plane selector, verifies its selected
faces against both the frozen manifest sets and the exact h0-to-h2 child
partition, maps selected scalar and three-component vector IDs through the
committed native `gsDofMapper` permutation, and compares SciPy and G+Smo
surface integrals. It does not assemble a stiffness matrix or solve.

Build the read-only geometry integral utility:

```bash
PKG_CONFIG_PATH=/tmp/gismo-s51-pinned/install/lib/pkgconfig rtk cmake \
  -S tests/references/gismo_elasticity \
  -B /tmp/gismo-s51-pinned/mapper-build -DCMAKE_BUILD_TYPE=Release
rtk cmake --build /tmp/gismo-s51-pinned/mapper-build --parallel 2
```

Run the all-manifest gate and generate its frozen artifact:

```bash
rtk python3 scripts/benchmarking/gismo_fieldcraft/audit_boundary_loads.py \
  --binary /tmp/gismo-s51-pinned/mapper-build/gsdof_surface_integral_audit \
  --gismo-source /tmp/gismo-s51-pinned \
  --gselasticity-source /tmp/gismo-s51-pinned/optional/gsElasticity \
  --gismo-build /tmp/gismo-s51-pinned/build \
  --gismo-install /tmp/gismo-s51-pinned/install \
  --output tests/references/gismo_elasticity/boundary_load_audit.json
```

All 15 manifests passed. The Rust selector gives support/load face counts
`5/1`, `20/4`, and `80/16` at h0, h1, and h2. Its scalar and vector IDs match
the pinned native G+Smo mapping for every selected face. Independent SciPy
and G+Smo geometry integrals agree with each other and the frozen target
(area `320 mm^2`, resultant `[2000,0,0] N`, moment `[0,40000,-100000] N mm`)
within `1e-10` relative error. The report SHA-256 is
`de2d4f5c66bf734b061230188da6c065c852f7d96de790c6cfb0cecd9a0ff524`; the
surface utility SHA-256 is
`674bffc242f73fce55bdb09e3e0d86c623dd35592a95d7f8b9c04d0d66d7f6d4`.
The audit took 17.846 s across all 15 manifest cases. Verify the committed
artifact and the exact face expansion without rerunning G+Smo with:

```bash
PYTHONDONTWRITEBYTECODE=1 rtk python3 -m unittest \
  discover -s tests/references/gismo_elasticity -p 'test_boundary_load_audit.py' -v
```

## Campaign runtime environment snapshot

`campaign_environment.py` captures and checks the host, compiler/runtime
versions, CMake and Cargo build settings, thread controls, process limits,
memory, executable hashes, and frozen input hashes. Its capture and check
modes only read metadata and hashes; they do not call a mechanical solver.
The recorded JSON contains 44 input hashes, both Rust and pinned G+Smo
toolchain evidence, and the hashes of the read-only G+Smo mapper and surface
integral utilities. It records that the G+Smo campaign mechanics executable
has not yet been pinned.

Capture the present host snapshot:

```bash
rtk python3 scripts/benchmarking/gismo_fieldcraft/campaign_environment.py capture \
  --root /tmp/sct-s51-elasticity-protocol \
  --rust-binary /tmp/sct-s51-rust-target/release/solidcraft-trivariate \
  --mapper-binary /tmp/gismo-s51-pinned/mapper-build/gsdof_mapper_audit \
  --surface-binary /tmp/gismo-s51-pinned/mapper-build/gsdof_surface_integral_audit \
  --gismo-source /tmp/gismo-s51-pinned \
  --gselasticity-source /tmp/gismo-s51-pinned/optional/gsElasticity \
  --gismo-build /tmp/gismo-s51-pinned/build \
  --mapper-build /tmp/gismo-s51-pinned/mapper-build \
  --gismo-install /tmp/gismo-s51-pinned/install \
  --manifest tests/references/gismo_elasticity/campaign_environment.json
```

After building the frozen Rust h0 assembly example, include its executable in
the snapshot with `--rust-h0-assembly-binary /path/to/gismo_fieldcraft_h0_assembly`.
The campaign gate remains closed until this binary and the pinned G+Smo
mechanics driver have both been validated and recorded.

Verify it against the current read-only capture with the same arguments and
`check` in place of `capture`:

```bash
rtk python3 scripts/benchmarking/gismo_fieldcraft/campaign_environment.py check \
  --root /tmp/sct-s51-elasticity-protocol \
  --rust-binary /tmp/sct-s51-rust-target/release/solidcraft-trivariate \
  --mapper-binary /tmp/gismo-s51-pinned/mapper-build/gsdof_mapper_audit \
  --surface-binary /tmp/gismo-s51-pinned/mapper-build/gsdof_surface_integral_audit \
  --gismo-source /tmp/gismo-s51-pinned \
  --gselasticity-source /tmp/gismo-s51-pinned/optional/gsElasticity \
  --gismo-build /tmp/gismo-s51-pinned/build \
  --mapper-build /tmp/gismo-s51-pinned/mapper-build \
  --gismo-install /tmp/gismo-s51-pinned/install \
  --manifest tests/references/gismo_elasticity/campaign_environment.json
```

The embedded manifest SHA-256 is
`be7193a05ab006bf42b1dc76656c6eb1d1592c6aefe92e4f6fb7a7bebb0d6a82`; the
JSON file SHA-256 is
`d65aa713e74556258250a5ff954595596433cf1973b10d7bf75d9e06cefb7dcb`.
All frozen compiler and runtime versions match. The present process can run
on CPUs 0–7; kernel capacity identifies CPUs 0–3 as the highest-capacity
class. The recorded governor is `powersave`, and the ambient required
single-thread variables are unset. The process-local wrapper supplies the
protocol values and pins its child to CPU 0 without changing the parent
affinity or governor. Its metadata-only probe passed. The owner reported the
`fieldcraft_nurbs_h1` raw-NURBS gate passing on the integration tree (1/1,
8.06 s); that test was not rerun on this branch. The G+Smo mechanics driver
and approved h0 pilot sequence are not recorded, so the pilot remains blocked.
The h0 q16 agreement is the pilot output needed before the corpus campaign.

Run a metadata-only child through the process-local wrapper:

```bash
rtk python3 scripts/benchmarking/gismo_fieldcraft/with_campaign_environment.py \
  --manifest tests/references/gismo_elasticity/campaign_environment.json \
  --cpu 0 -- python3 -c 'import os; print(sorted(os.sched_getaffinity(0))); print(*(f"{name}={os.environ[name]}" for name in ("OMP_NUM_THREADS", "OMP_DYNAMIC", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")), sep="\n")'
```

Verify the locked environment artifact and deterministic serializer without
rerunning the native audit utilities:

```bash
PYTHONDONTWRITEBYTECODE=1 rtk python3 -m unittest \
  discover -s tests/references/gismo_elasticity -p 'test_campaign_environment.py' -v
```

## Pre-run gate status

### Closed by pinned artifacts and audits

- The independent geometry oracle is already frozen at SHA-256
  `962cb666866372b42aae7a93df3ad67e66a63c979712e7c6313f48470e18a74f`;
  its pinned report has 5/5 cases with valid rebuild/source certificates and
  passing STEP qualification. This gate is closed by the existing artifact;
  no new geometry measurement was run here.
- The configured pinned G+Smo/gsElasticity build and actual native mapper
  permutation for all 15 manifests are now verified in
  [`gismo_mapper_audit.json`](gismo_mapper_audit.json). The SHA check and
  component/C0 assertions are also covered by `test_gismo_mapper.py`.
- The support/load face mapping and q16 geometric integral gate for all 15
  manifests is now verified in [`boundary_load_audit.json`](boundary_load_audit.json).
  `test_boundary_load_audit.py` checks the frozen selectors, exact refinement
  expansion, G+Smo scalar/vector ID correspondence, integral values, and
  report SHA. This closes the geometric load gate only.
- The owner-reported asymmetric XML wrapper witness passed for two patches and
  one interface: 396 free DOFs with the interface versus 432 without it, 90
  trace pairs at identical indices, q16 affine residual `7.73962e-11`, trace
  error `2.22e-16`, position error `2.842e-14`, and derivative error
  `7.105e-14`. This remains a wrapper/API witness only.

### Still open before a FieldCraft pilot

- The raw-NURBS Rust path gate was reported as passing on the integration tree;
  its command/artifact has not been independently captured on this branch.
- The G+Smo h0 mechanics executable is not yet pinned, and the owner-approved
  h0 pilot sequence is not recorded. The environment wrapper has been tested
  with CPU 0 and the frozen thread variables in a child process.
- The h0 q16 agreement has not been run. It is the proposed first pilot result
  and is required before the corpus campaign, not before that pilot.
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

The manifest, synthetic SciPy, mapper, support/load, and environment checks can be
run together with:

```bash
PYTHONDONTWRITEBYTECODE=1 rtk python3 -m unittest discover -s tests/references/gismo_elasticity -p 'test_*.py' -v
```

The G+Smo mapper audit itself took 2.515 s across all 15 manifests, and the
support/load geometry audit took 17.846 s across all 15 cases. These are
pre-run audit durations, not solver timings. The combined structural,
synthetic, mapper, boundary-audit, and environment suite passed 22 tests in
29.894 s. The six environment tests pass in 1.311 s; the metadata-only wrapper
probe took 0.169 s. It
includes a single rational affine patch, two adjacent rational patches sharing nine C0
trace IDs with a non-unit constant face-weight ratio, and a unit-area constant
traction face. The affine tests check coefficient recovery, strain energy,
free residual, and force/moment equilibrium. The total is a test duration, not
a FieldCraft performance observation. The recorded Python/NumPy/SciPy versions
match the protocol. The committed campaign environment snapshot records the
current machine; its affinity and thread settings are not yet qualified for a
campaign run.

Reproduce the neutral files from the repository root with:

```bash
rtk python3 scripts/benchmarking/gismo_fieldcraft/manifest.py
```

Run only the structural pre-run checks with:

```bash
rtk python3 -m unittest discover -s tests/references/gismo_elasticity -p 'test_manifest.py' -v
```
