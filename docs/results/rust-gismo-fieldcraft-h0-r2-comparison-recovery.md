# FieldCraft h0 Rust/G+Smo r2 comparison-only recovery

**Kind: Claim. Comparison-only re-evaluation; no mechanics are rerun.**

## Why a comparison-only recovery is needed

The original r1 and r2 protocols, the q16/q32 mechanics outputs, and the
adapter retry protocol are preserved unchanged. The first comparison under
the retry protocol produced a refusal before evaluating any numerical gate:
`rust_solve.support_reaction_n must be a list of 513 values`.
That refusal JSON is preserved at
`docs/results/rust-gismo-fieldcraft-h0-r2-retry/comparison.json` with SHA-256
`f75e1f6db943a7bc9586362c5b9f5a6f702859651fbd4a0453998c265939a9fa`.

The refusal is a checker/schema mismatch. The Rust
`solidcraft_mechanical_result_v1` writer stores `support_reaction_n` as a
three-component global reaction resultant, not as 513 per-DOF values. This is
also the convention in the independent Rust reference audit. The old
comparison helper incorrectly treated the aggregate field as a per-DOF
vector.

The comparison helper now checks the reported three-component Rust reaction
resultant against the independently reconstructed sum of `(K*u-F)` over the
fixed DOFs, using the original force-balance gate. It retains the separate
reduced-residual gate, fixed-DOF selection, independently reconstructed
reaction moment comparison, and all other original gates. No thresholds,
solver outputs, inputs or physical quantities changed. The relevant frozen
gates remain: force balance `<=1e-8`, moment balance `<=1e-8`, and independently
recomputed reduced residual `<=1e-9`.

This reaction-resultant comparison is qualified here for the conforming h0
system. It does not claim per-DOF reaction reporting and should not be
generalized without review to multipoint constraints or hanging interfaces.

The comparison-helper tests pass 11/11 after changing their Rust fixture to
the actual three-component schema and adding a refusal test for an incorrect
reported resultant. No mechanics were executed by those tests.

## Frozen observation set and code pins

This procedure reads the already completed observations only. It launches no
solver and writes a new comparison report at
`docs/results/rust-gismo-fieldcraft-h0-r2-retry/comparison-corrected.json`.

Original r2 protocol SHA-256: 0918eb7f942225d2d4ffeb2bf784f5c6d7a497cc4d8e55a9ae4bd701e2a98ccb
Adapter retry protocol SHA-256: f25af027178306106d8d7428ba0d1a70358c58117c77443be05237ef916c32ae
Retry input manifest SHA-256: b4e791ac6de0028214ef0423eec48ef96312c02dd55a3fc43d8ee8f102d7eaf1
Retry G+Smo binary SHA-256: b85febd8a6202100133fba67936d4f4e5ab2b9d9ba1e9c62b254a455b383cc04
Retry G+Smo adapter source SHA-256: 4a9760ed13a9c71b695a1f154077b283355007cbf5f3fce12a44b5dfa8c39be3
R2 comparison adapter SHA-256: 3e19321a62366cba3d959b88cc5b712c475ba0bf267fc07ebe6d513468e6c7cc
Reaction-schema comparison helper SHA-256: d357f210ff9b68e97c190bf84fcc0b0bce6e6df52e2b3295dc40386395e92672
Rust q16 K/F SHA-256: cbf27d2627565e88560715951df79722b570007aac12678828d9f56e0b912309
Rust q16 solve SHA-256: 50b7784f25c4c8b3bb1f9c1d5c0b1bec6487c5f1d20b53456e2db4b39dd206a5
G+Smo q16 solve SHA-256: 6f8d64727a1f4ae5a26bdad1eeee4d0180e0430b409cd8daf4fc6ab234605e37
Rust q32 K/F SHA-256: 9500343c6e6cbd00f903d15c7eb8153e5e036a4b5d22882d160631475c5b9125
Rust q32 solve SHA-256: 28617721609347f71165a1176a5284be5fed56e89992ea0162d0b8cf6edc20c0
G+Smo q32 solve SHA-256: 3234ddd9e6c539204aae25becf993a09287c1918a0caf8c9a77db9c62535aac1

The SciPy q16/q32 oracles, geometry bundles, manifest, boundary/load audit,
analysis maps, solver binaries and frozen thresholds are exactly those pinned
by the referenced r2 retry protocol and input manifest. The q16 Rust results
are reused at the exact hashes above; q32 results were generated under the
same retry protocol and are likewise fixed by these hashes.

## Comparison command

After this record and all referenced solver outputs are committed, run only
the comparator below. `--protocol-sha256` must be the SHA-256 of this
committed file. Do not rerun or overwrite any solver result.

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
  --output docs/results/rust-gismo-fieldcraft-h0-r2-retry/comparison-corrected.json
```

The comparator must report every gate as passed for the h0 q16/q32 comparison
to qualify. If it reports a numerical failure, preserve it as a failure under
this comparison-only procedure; do not adjust the threshold or alter any
solver observation.
