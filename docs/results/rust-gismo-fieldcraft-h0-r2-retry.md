# FieldCraft h0 Rust/G+Smo numerical comparison — continuation after adapter correction

**Kind: Claim. Frozen before the next mechanics execution.**

## Scope and preserved failures

This is a new execution continuation for the single `fieldcraft_x64_y64` h0
case. It does not modify the original r1 record, the original r2 protocol, or
the failed r2 resume attempt. The r2 resume attempt produced a valid Rust q16
solution, then G+Smo stopped before assembly because the adapter called
`setInt("quA", 0)` although pinned G+Smo declares `quA` as a real-valued
option. The failure and completed Rust output are preserved in
[`rust-gismo-fieldcraft-h0-r2-resume-attempt-01.md`](rust-gismo-fieldcraft-h0-r2-resume-attempt-01.md).

The adapter now calls `setReal("quA", 0.0)` for both G+Smo assemblers. The
requested quadrature remains `quA=0`, `quB=16|32`, so the effective Gauss
order remains q16/q32. This changes the adapter executable only. Geometry,
bundles, Rust executables, SciPy references, mechanical inputs, spaces,
solver tolerances, and acceptance gates are unchanged.

The already completed Rust q16 K/F assembly and Rust q16 solve are reused by
their committed hashes. The continuation writes all new G+Smo and q32 outputs
under `docs/results/rust-gismo-fieldcraft-h0-r2-retry/`, preserving the
earlier attempt's outputs and error logs.

## Frozen inputs and executable provenance

Input manifest: `tests/references/gismo_elasticity/fieldcraft_h0_r2_retry_inputs.json`
Input manifest SHA-256: b4e791ac6de0028214ef0423eec48ef96312c02dd55a3fc43d8ee8f102d7eaf1
Original r2 protocol SHA-256: 0918eb7f942225d2d4ffeb2bf784f5c6d7a497cc4d8e55a9ae4bd701e2a98ccb
Prior r2 resume protocol SHA-256: 0ea4b9567b8e9e1030a444f9f100da77195b9b69502209f889034ce35612fbb2
Prior q16 failure report SHA-256: 9485321f2a3b16ae700f7a5e1c316b9a99e0ecb4030a1add8d8345fd0468a02b
Candidate source commit: 23428ea6643b97ae2066446927c3e967866326ac
G+Smo source commit: 0cf223f37f1ccb367dd7253937cee01c22ef881e
gsElasticity source commit: 48967e96d7c38ec84df62f6cedae275c11a75570
G+Smo driver binary SHA-256: b85febd8a6202100133fba67936d4f4e5ab2b9d9ba1e9c62b254a455b383cc04
G+Smo solver adapter source SHA-256: 4a9760ed13a9c71b695a1f154077b283355007cbf5f3fce12a44b5dfa8c39be3
Rust CLI binary SHA-256: 2a5f1f6c9dbf51699fd2cdcc8c958e133a930de29d7db6223d74baf2181ef2d2
Rust K/F binary SHA-256: 3d49d4b49902f74f32758a249847caecdb27db05a14fbd45fcf91e4c5193be67
Comparator source SHA-256: 3e19321a62366cba3d959b88cc5b712c475ba0bf267fc07ebe6d513468e6c7cc
Rust q16 K/F artifact SHA-256: cbf27d2627565e88560715951df79722b570007aac12678828d9f56e0b912309
Rust q16 solve artifact SHA-256: 50b7784f25c4c8b3bb1f9c1d5c0b1bec6487c5f1d20b53456e2db4b39dd206a5
Prepared q16 mechanical job SHA-256: 078833ab129fecc43814bc8d7097cfdde8c3828c43e39d9a66561d47f7481126
Prepared q32 mechanical job SHA-256: d2387f804e36c918e5990a6daff0d275f8894f8a7dd113c7974edbe4db334019
G+Smo q16 validate-only SHA-256: a520102d7650167831758466dc7c5091511567d791e35aa82f9a50822e42ed37
G+Smo q32 validate-only SHA-256: e1597cc46514a718b0d65b89b04f3b41c7b956317c3b527279196e57fe8f8e8a

The new validate-only records identify the corrected G+Smo binary and confirm
10 patches, 11 C0 interfaces, 171 scalar Q2/C0 DOFs, 513 vector DOFs, five
support faces, one load face, area 320 mm², and resultant `[2000,0,0] N`. Both
records explicitly state that mechanics were not assembled and no solver was
invoked.

The input manifest additionally pins the existing q16/q32 G+Smo bundles,
source/audit files and SciPy results. Its Rust binary hashes are unchanged
from the original r2 manifest.

## Mechanical problem and unchanged gates

The case is FieldCraft `x64_y64`, level h0, ten patches, eleven C0 interfaces,
rational tensor-product Q2, isotropic linear elasticity with `E=210000 MPa`
and `nu=0.3`, all displacement components fixed on five faces, and uniform
`+x` traction of `6.25 MPa` on one face. Expected loaded area and resultant
are `320 mm²` and `[2000,0,0] N`. Both engines use tensor Gauss-Legendre q16
and q32 per parametric direction for volume and boundary integration.

The gates are unchanged from the original r2 protocol:

| Quantity | Gate |
|---|---:|
| q16 and q32 stiffness relative Frobenius defect versus SciPy and between Rust/G+Smo | `<= 2e-8` |
| q16 and q32 force relative 2-norm defect versus SciPy and between Rust/G+Smo | `<= 2e-10` |
| q16 and q32 displacement coefficient error versus SciPy and between Rust/G+Smo | `<= 2e-8` |
| Physical displacement L2 error versus SciPy under independent q32 integration | `<= 2e-8` |
| q16 strain energy versus SciPy and Rust/G+Smo q16 energy difference | `<= 2e-8` |
| Each q16/q32 reported strain energy versus `uᵀKu/2` | `<= 2e-8` |
| Each solver's q16-to-q32 relative strain-energy difference | `<= 5e-8` |
| Independently recomputed reduced residual | `<= 1e-9` |
| Work/energy, force balance and moment balance | `<= 1e-8` |
| Matrix symmetry defect | `<= 1e-12` |
| Loaded area and resultant relative error | `<= 1e-10` |

## Frozen execution commands

Run the following commands from the repository root, sequentially. Every
output path is new and must not already exist. Set the four thread variables
as shown for each solver invocation. A nonzero exit or missing output stops
the sequence; retain all outputs and report the failure without changing the
protocol or gates.

1. G+Smo q16 mechanics:

```sh
env OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /tmp/sct-gismo-final-build/fieldcraft_elasticity \
  --bundle /tmp/sct-gismo-frozen-pilot-bundles/q16 \
  --quadrature-order 16 \
  --output docs/results/rust-gismo-fieldcraft-h0-r2-retry/q16/gismo.json \
  --run-r2
```

2. Rust K/F q32:

```sh
env OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  target/release/examples/gismo_fieldcraft_h0_assembly --r2 \
  tests/references/gismo_elasticity/manifests/fieldcraft_x64_y64_h0.json q32 \
  docs/results/rust-gismo-fieldcraft-h0-r2-retry/q32/rust-kf.json
```

3. Rust solve q32, using the q32 job prepared and pinned by the original
r2 preflight:

```sh
env OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  target/release/solidcraft-trivariate solve-job \
  docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.model.json \
  docs/results/rust-gismo-fieldcraft-h0-r2/q32/mechanical-job.json \
  docs/results/rust-gismo-fieldcraft-h0-r2-retry/q32/rust-solve.json
```

4. G+Smo q32 mechanics:

```sh
env OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /tmp/sct-gismo-final-build/fieldcraft_elasticity \
  --bundle /tmp/sct-gismo-frozen-pilot-bundles/q32 \
  --quadrature-order 32 \
  --output docs/results/rust-gismo-fieldcraft-h0-r2-retry/q32/gismo.json \
  --run-r2
```

5. Compare the two engines against the pinned SciPy oracle:

```sh
env OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -B scripts/benchmarking/gismo_fieldcraft/compare_h0_r2.py \
  --manifest tests/references/gismo_elasticity/manifests/fieldcraft_x64_y64_h0.json \
  --index tests/references/gismo_elasticity/manifests/index.json \
  --boundary-load-audit tests/references/gismo_elasticity/boundary_load_audit.json \
  --r2-input-manifest tests/references/gismo_elasticity/fieldcraft_h0_r2_retry_inputs.json \
  --input-manifest-sha256 b4e791ac6de0028214ef0423eec48ef96312c02dd55a3fc43d8ee8f102d7eaf1 \
  --protocol-sha256 <SHA-256 of this committed file> \
  --scipy-q16 docs/results/rust-gismo-fieldcraft-h0-pilot/q16/scipy.json \
  --scipy-q32 docs/results/rust-gismo-fieldcraft-h0-pilot/q32/scipy.json \
  --rust-assembly-q16 docs/results/rust-gismo-fieldcraft-h0-r2/q16/rust-kf.json \
  --rust-solve-q16 docs/results/rust-gismo-fieldcraft-h0-r2/q16/rust-solve.json \
  --gismo-q16 docs/results/rust-gismo-fieldcraft-h0-r2-retry/q16/gismo.json \
  --rust-assembly-q32 docs/results/rust-gismo-fieldcraft-h0-r2-retry/q32/rust-kf.json \
  --rust-solve-q32 docs/results/rust-gismo-fieldcraft-h0-r2-retry/q32/rust-solve.json \
  --gismo-q32 docs/results/rust-gismo-fieldcraft-h0-r2-retry/q32/gismo.json \
  --output docs/results/rust-gismo-fieldcraft-h0-r2-retry/comparison.json
```

The SciPy q16/q32 records are reused only because their hashes and bundle
inputs remain unchanged. The q16 Rust K/F and solve results are likewise
reused only at the exact hashes above. The comparator independently checks
the committed source inputs, binaries, bundles, solution records and all
frozen acceptance gates. A passing result requires actual successful Rust and
G+Smo solutions at both quadrature orders; validate-only outputs do not count
as mechanics.

## Interpretation limits

This continuation is a numerical agreement check on one geometry and h0
space. It makes no performance claim, does not cover h1/h2, other geometries,
partial-interface mechanical assembly, or C1/G1 continuity, and is not a
general qualification of G+Smo interoperability.
