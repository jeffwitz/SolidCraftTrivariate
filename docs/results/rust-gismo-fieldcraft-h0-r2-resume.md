# FieldCraft h0 Rust/G+Smo numerical comparison — r2 execution resume

**Kind: Claim. This continuation was frozen before the remaining r2 mechanics runs.**

## Purpose and relationship to the original r2 protocol

This document resumes, but does not replace or rewrite, the frozen protocol
[`rust-gismo-fieldcraft-h0-r2.md`](rust-gismo-fieldcraft-h0-r2.md). Its inputs,
Q2/C0 analysis spaces, physical problem, q16/q32 quadrature orders, binaries,
preflight plan, comparator and all numerical acceptance gates remain unchanged.
The original protocol and its r1 failure record remain immutable.

The first r2 execution was started only after the original r2 protocol,
preflight plan, input manifest and validation artifacts had been committed.
Its q16 Rust K/F assembly, invoked under the original pinned runner
`e53417d44ed7537ca79ac6e8b36e9549974506ce71c3015a1323deb0fbcc9b2e`, completed
successfully and wrote the JSON artifact below. The old runner then exited
because it looked for `rust_kf.json`, while
the pinned command writes `rust-kf.json`. No Rust solve, G+Smo mechanics run,
q32 assembly or cross-engine comparison was performed in that attempt.

This continuation reuses the already completed q16 K/F result after checking
its committed SHA-256 and metadata. The updated runner derives commands again
from the pinned inputs, verifies the committed preflight plan and prepared
jobs, skips that q16 assembly, and runs the remaining pinned q16/q32 stages.
The stdout and stderr logs are retained and hash-pinned below for review; the
runner checks that these logs exist but relies on the committed result hash
and result metadata, rather than the log text, to validate the reused K/F
artifact.

## Frozen pins for this continuation

Prior r2 protocol SHA-256: 0918eb7f942225d2d4ffeb2bf784f5c6d7a497cc4d8e55a9ae4bd701e2a98ccb
Input manifest SHA-256: 17c40a6205250a1815aa6323616e99afd60fa4e0a43328d06e4c5611add08bee
Runner SHA-256: 7c8b241207aafb3f98ca0f1a4bd58eedd863296544574cb4b86f48587250edc2
Comparator SHA-256: 3e19321a62366cba3d959b88cc5b712c475ba0bf267fc07ebe6d513468e6c7cc
Preflight plan SHA-256: 7b57e6bd0968d3e04a790b8e07ce6b870ba4cb1d0e2ada95da620dfc51bbc7f7
G+Smo q16 validate-only SHA-256: 79693f130ed5200d378fca4f90072558c5ec2d9435a5493c64c3410955a81a9c
G+Smo q32 validate-only SHA-256: 27dd2f27e19ff51d947a0abf7dc6ed36989a28a9800ea4f0f6888d46d13cad0b
Reused q16 Rust K/F SHA-256: cbf27d2627565e88560715951df79722b570007aac12678828d9f56e0b912309
Reused q16 Rust K/F stdout SHA-256: a1199ade9ac2999e0914c0c3093fda9d62f251a92e4fe4866af96de8aa2139ad
Reused q16 Rust K/F stderr SHA-256: e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855

The reused result records `case=x64_y64`, `level=0`, `quadrature_order=16`,
the pinned source manifest/model and K/F binary hashes, `mechanics_solved=false`,
10 patches, 171 scalar DOFs, 513 vector DOFs, 320 mm² loaded area and an
applied resultant of approximately `[2000,0,0] N`. It is an assembled system,
not a completed mechanical solution.

## Execution and unchanged acceptance gates

After this document, the reused q16 result and its logs are committed and
published, the remaining sequence is invoked with:

```sh
python3 -B scripts/benchmarking/gismo_fieldcraft/run_h0_r2.py \
  --execute \
  --input-manifest-sha256 17c40a6205250a1815aa6323616e99afd60fa4e0a43328d06e4c5611add08bee \
  --sequence-sha256 <SHA-256 of this committed file>
```

The remaining run order is Rust `solve-job` q16, G+Smo mechanics q16, Rust
K/F q32, Rust `solve-job` q32, G+Smo mechanics q32, and the numerical
comparator. No existing output may be overwritten. A failed stage or gate is
preserved as a failure; the protocol, inputs and thresholds are not adjusted
after observing a result.

The numerical gates are exactly those in the original r2 protocol:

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

This resume does not add a performance claim, warmups, repetitions, other
geometries or refinement levels. h1/h2 remain a separate future protocol.
